#R CODE FOR DATA ANALYSIS FOR WEEKLY ARG METAGENOME DATA

#load packages 
library(tidyverse)
library(here)
library(readxl)
library(vegan)
library(data.table) #to load in large data sets faster
library(cowplot) #for adding salinity arrow to stacked bar graphs
library(dplyr) #for making summary tables
library(tidyr) #for making summary tables
library(writexl) #for exporting tables into excel 
library(ggnewscale) #to add an additional scale for ellipses on pcoa plots
library(ggh4x) #for adding second x axis label under replicate numbers
library(ggh4x) #for centering location names under the 3 replicates on x axis
library(patchwork) #allow plots to be combined together into one plot
library(grid)
library(purrr)

#### ====================================================================== ####
#LOADING IN AND CONCATENTING .MAPSTAT.FILTERED AND .MAPSTAT FILES FOR EACH SAMPLE

#load in and concat all of the mapstat.filtered kma_panres (ARG hits) files that I downloaded from premise using filezilla

input_directory <- "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/raw_data/panres_files" # file path


list.files(input_directory, recursive = TRUE)

file_pattern <- ".mapstat.filtered"


panres_files <- list.files(input_directory,
                           pattern = file_pattern,
                           full.names = TRUE,
                           recursive = TRUE)


# Fix the name of the files to match the sample id
panres_file_names <- gsub(input_directory, "", panres_files) # replace input directory with blank space
panres_file_names <- gsub(file_pattern, "", panres_file_names) # replace file pattern with blank space
panres_file_names <- gsub("\\/", "", panres_file_names) # remove forward slashes, need to escape the forward 

names(panres_files) <- panres_file_names


panres_files # check they are all there

# Read in the panres files and concatenate them by sample id
panres_file_concat <- map_dfr(panres_files, 
                              ~read_tsv(.x,
                                        skip = 6,  col_types = cols(.default = "c")),  # read everything as character first # skip = number of hashtag lines (excluding column titles)
                              .id = "sampleid")

#infer the correct type per column after everything is combined as character
panres_file_concat <- panres_file_concat %>%
  type_convert()

#rename column 2 
names(panres_file_concat)[2] <- "RefSequence"


#now do the same for the .mapstat kma_mOTU files (bacteria hits)

input_directory_mOTUs <- "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/raw_data/mOTU_files" # file path


list.files(input_directory_mOTUs, recursive = TRUE)

file_pattern2 <- "\\.mapstat$"


mOTU_files <- list.files(input_directory_mOTUs,
                           pattern = file_pattern2,
                           full.names = TRUE,
                           recursive = TRUE)

# Fix the name of the files to match the sample id
mOTU_file_names <- gsub(input_directory_mOTUs, "", mOTU_files) # replace input directory with blank space
mOTU_file_names <- gsub(file_pattern2, "", mOTU_file_names) # replace file pattern with blank space
mOTU_file_names <- gsub("^/", "", mOTU_file_names) # remove forward slashes, need to escape the forward 

names(mOTU_files) <- mOTU_file_names

mOTU_files # check they are all there

# Read in the files and concatenate them by sample id
#old method- now using data.table to speed it up
#mOTU_file_concat <- map_dfr(mOTU_files, 
                              #~read_tsv(.x,
                                        #skip = 6,  col_types = cols(.default = "c")),  # read everything as character first # skip = number of hashtag lines (excluding column titles)
                              #.id = "sampleid")


# Read files and combine them into one data table using data.table package
mOTU_file_concat <- rbindlist(
  lapply(names(mOTU_files), function(sample_id) {
    dt <- fread(mOTU_files[[sample_id]], skip = 6,
      sep = "\t",colClasses = "character")
    dt[, sampleid := sample_id]
    dt
  }),
  use.names = TRUE, fill = TRUE)

#move sampleid to the first column
setcolorder(mOTU_file_concat, c("sampleid", setdiff(names(mOTU_file_concat), "sampleid")))

# Check dimensions of the combined data
dim(mOTU_file_concat)

#check beginning of combined data
head(mOTU_file_concat)

#check sample ids in combined data
unique(mOTU_file_concat$sampleid)

#check number of rows per sample
table(mOTU_file_concat$sampleid)

#infer the correct type per column after everything is combined as character
mOTU_file_concat <- mOTU_file_concat %>%
  type_convert()

#rename column 2 
names(mOTU_file_concat)[2] <- "RefSequence"

# add "mOTU_" to all column names except sampleid to be able to differentiate it
#from the panres_concat file
colnames(mOTU_file_concat)[-1] <- paste0("mOTU_", colnames(mOTU_file_concat)[-1])

#### ====================================================================== ####
#REMOVE ANYTHING WITH A SAMPLE ID GREATER THAN 451 
#(JUST KEEPING SEPT - DEC 2025 SAMPLES FOR THIS ANALYSIS)

#only keep sample ids <= 451 in panres data
panres_file_concat <- panres_file_concat %>%
  filter(sampleid <= 451)

#only keep sample ids <= 451 in microbial data
mOTU_fragment_concat<- mOTU_file_concat %>%
  filter(sampleid <= 451)


#### ====================================================================== ####
#CALCULATE FRAGMENT COUNT SUMS 

#calculate panres (ARG) total fragment sum for each sampleid (produces one sum per sampleid)
panres_fragment_sums <- panres_file_concat %>%
  group_by(sampleid) %>%
  summarise(sum_panres_fragmentCount = sum(as.numeric(fragmentCount), na.rm = TRUE))


#calculate mOTU (bacterial) fragment sum for each sampleid
mOTU_fragment_sums <- mOTU_file_concat %>%
  group_by(sampleid) %>%
  summarise(sum_mOTU_fragmentCount = sum(as.numeric(mOTU_fragmentCount), na.rm = TRUE))


#### ====================================================================== ####
#LOADING IN AND JOINING METADATA

#load in metadata file that contains the PanRes info
PanRes_metadata <- read_xlsx("C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/panres_annotations.xlsx", 
                             sheet = 1, 
                             col_types = c("text", "text", "text", "text", "text", "numeric", "text", "text"))


#load in weekly metadata csv file (contains dates, sites, chlorophyll, etc for each sample id)
weekly_metadata <- read_csv("C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/raw_data/Metadata_ARG_metagenome_samples.csv")

#remove NAs
weekly_metadata <- weekly_metadata %>% 
  filter(if_any(everything(), ~ !is.na(.)))

#name the months according to their number
weekly_metadata <- weekly_metadata %>%
  mutate(
    Month = factor(
      month_pull,
      levels = c(9, 10, 11, 12),
      labels = c("September", "October", "November", "December")))


#join all metadata files to the panres concatenated files 
all_joined <- panres_file_concat %>%
  left_join(weekly_metadata, by = "sampleid") %>% #left join in my weekly metadata
  left_join(PanRes_metadata, by = c("RefSequence" = "cluster_representative")) %>% #left join in the PanRes metadata
  left_join(panres_fragment_sums, by = "sampleid") %>%  #left join in calculated panres fragment count sums for each sample id
  left_join(mOTU_fragment_sums, by = "sampleid")#left join in mOTU sums to have bacteria data to standardize to 

#check what sample ids are in weekly_metedata but not in panres_files_concat
#this shows which samples had no ARGs
#(377 was unable to be sequenced which is a LAMP November sample)
setdiff(weekly_metadata$sampleid, panres_file_concat$sampleid)


#remove NAs
all_joined_NoNA <- all_joined[!is.na(all_joined$class), ]

#set the order of the locations 
all_joined$Location <- factor(
  all_joined$Location,
  levels = c("MAIN", "LAMP", "WIS", "NBL", "JEL", "HILT", "CML")) 

#group the locations based on fresh vs salty
all_joined <- all_joined %>% 
  mutate(
    Shape = case_when(
      Location %in% c("CML", "JEL", "HILT", "NBL") ~ "Tidal sites",
      Location %in% c("WIS", "LAMP", "MAIN") ~ "Nontidal sites"))


#look into ARG classes showing up as NA:

#Check whether the seven ARGs exist in PanRes_metadata
na_ARGs %>%
  distinct(RefSequence) %>%
  left_join(PanRes_metadata,
    by = c("RefSequence" = "cluster_representative")) %>%
  select(RefSequence, class)
#all 8 rows still have NA for class after joining directly to PanRes_metadata

#Check whether the seven unique reference IDs exist in PanRes_metadata
na_ARGs %>%
  ungroup() %>%
  distinct(RefSequence) %>%
  anti_join(PanRes_metadata,
    by = c("RefSequence" = "cluster_representative"))
#Three reference IDs are missing from PanRes_metadata:
#pan_2197_v1.0.1, pan_13053_v1.0.1, pan_3602_v1.0.1 

PanRes_metadata %>%
  filter(cluster_representative %in% na_ARGs$RefSequence) %>%
  select(cluster_representative, class)
#Four reference IDs are present, but their class is NA
#1 pan_12664_v1.0.1       NA   
#2 pan_6161_v1.0.1        NA   
#3 pan_6625_v1.0.1        NA   
#4 pan_8597_v1.0.1        NA   
#these 4 are Present in PanRes metadata, but their classes are unassigned.

#rename NA arg class to "unclassified"
all_joined <- all_joined %>%
  mutate(
    class = ifelse(is.na(class), "Unclassified", class))



#### ====================================================================== ####
#CALCULATIONS FOR STANDARDIZED COUNTS, MEANS, STANDARD ERROR 

#calculate each ARG class fragment count / mOTU fragment sum for that sample id
#(it will become a new column in all_joined)
all_joined <- all_joined %>%
  ungroup() %>% 
  group_by(sampleid) %>% 
  mutate(fragmentCount_prop_eachARG = 
           as.numeric(fragmentCount) / as.numeric(sum_mOTU_fragmentCount)*10000) 
#multiply by 10,000 so the ouput isn't so tiny


#calculate ARG fragment count sum / mOTU fragment count sum for each sampleid
all_joined <- all_joined %>%
  mutate(fragmentCount_prop_all = 
           as.numeric(sum_panres_fragmentCount) / as.numeric(sum_mOTU_fragmentCount)*10000)
#multiply by 10,000 so the ouput isn't so tiny


#means and standard error for fragment counts for each class per month per site
ARG_summary <- all_joined %>%
  group_by(Location, Month, class) %>%
  summarise(
    mean_abundance = mean(fragmentCount_prop_eachARG, na.rm = TRUE),
    sd = sd(fragmentCount_prop_eachARG, na.rm = TRUE),
    n = sum(!is.na(fragmentCount_prop_eachARG)),
    SE = sd / sqrt(n),
    .groups = "drop")

#means and standard error per month and site
ARG_summary2 <- all_joined %>%
  group_by(Location, Month) %>%
  summarise(
    mean_frags = mean(fragmentCount_prop_eachARG, na.rm = TRUE),
    sd_frags = sd(fragmentCount_prop_eachARG, na.rm = TRUE),
    .groups = "drop")

#chlorophyll means per site and month 
chlorophyll_summary <- weekly_metadata %>%
  group_by(Location, month_pull) %>%
  summarise(
    mean_chlor = mean(chlorophyll_ug_per_L, na.rm = TRUE),
    sd_chlor = sd(chlorophyll_ug_per_L, na.rm = TRUE),
    .groups = "drop") %>%
  mutate(Month = factor(
      month_pull,
      levels = c(9, 10, 11, 12),
      labels = c("September", "October",
                 "November", "December"))) #name the months according to their number

#### ====================================================================== ####
#GRAPHS

#set color palletes for ARGs, sites, and months

ARG_palette <- c(
  "#B8B8E8", 
  "#A8D5BA", 
  "#F6C98B",  
  "#A6CEE3",  
  "#6FB5AA", 
  "#EBC0C8",
  "#F4A582",
  "#C4A58A")

Site_palette <- c(
  "LAMP" = "#332288",  
  "MAIN" = "#882255", 
  "WIS"  = "#D55E00",  
  "JEL"  = "#117733",  
  "NBL"  = "#E69F00", 
  "HILT" = "#CC79A7",  
  "CML"  = "#994F00")

Month_palette <- c(
  "October" = "#E69F00",  
  "November"   = "#009E73",  
  "September"  = "#56B4E9",  
  "December"  = "#332288")  

#### ====================================================================== ####
#STACKED BAR GRAPHS 

#all_bars is the same for the first two stacked bar graphs, so can just add <+ all_bars> to the ggplot script 
all_bars <- list(geom_col(position = "stack"),
                       theme_classic())


#stacked bar plot of site vs raw fragment count (unstandardized counts)
ggplot(all_joined, aes(x = Location, y = fragmentCount, fill = class)) + all_bars +  
  labs( x = "Site", y = "Fragment Count", title = "ARG abundance by month",
  fill = "ARG Class") + scale_fill_manual(values = ARG_palette) + 
  facet_wrap(~Month) + theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.text = element_text(size = 8))

  
#stacked bar plot of site vs standardized fragment count(to mOTU sums)
#FOR RARGOM POSTER
stacked_bar <- ggplot(all_joined, aes(x = Location, y = fragmentCount_prop_eachARG, fill = class)) + 
  all_bars + labs( x = "Site", y = " Cumulative standardized ARG fragment count", fill = "ARG Class") +
    scale_fill_manual(values = ARG_palette) + 
  facet_wrap(~Month, ncol = 1, nrow = 5) +  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 11), 
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14), axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 12), strip.text = element_text(size = 14, face = "bold")) +geom_vline( xintercept = 3.5,linetype = "dashed",color = "#C0392B",linewidth = 0.8) #add vertical line to distinguish between fresh and salty sites

stacked_bar

#create an arrow panel (for adding salinity arrow)
arrow_plot <- ggplot() + annotate(
    "segment",x = 1, xend = 7,y = 1, yend = 1,arrow = arrow(
      length = unit(0.4, "cm"),
      type = "closed"), linewidth = 0.9, color = "#C0392B") +
  annotate("text",x = 4, y = 0.5,label = "Increasing salinity",
    size = 5, color = "#C0392B") +
  scale_x_continuous(limits = c(0.5, 7.5)) +
  scale_y_continuous(limits = c(0, 1.5)) +
  theme_void()


#combine stacked bar graph and arrow panel
ARG_stacked_bar <- plot_grid(stacked_bar,arrow_plot, ncol = 1, rel_heights = c(1, 0.08), align = "v")

ARG_stacked_bar


#NOW MAKE ARG CLASS BARPLOT, BUT UNSTACK THE REPLICATES

#assign location and replicate order
location_order <- c("MAIN", "LAMP", "WIS", "NBL", "JEL", "HILT", "CML")
replicate_order <- c("1", "2", "3")

correct_order <- unlist(lapply(location_order, function(loc) {
  paste(loc, replicate_order, sep = "-")}))

#set x axis labeling with sites and replicates accordingly 
all_joined <- all_joined %>%
  mutate(
    Location = factor(Location, levels = location_order),
    DNA_Number = factor(DNA_Number, levels = replicate_order),
    Location_Replicate = factor(
      paste(Location, DNA_Number, sep = "-"),
      levels = correct_order))

# Create alternating gray backgrounds
site_background <- data.frame(
  xmin = c(3.5, 9.5, 15.5),
  xmax = c(6.5, 12.5, 18.5))


site_background <- data.frame(
  Location = unique(sub("-.*", "", all_joined$Location_Replicate))) %>%
  mutate(
    site_number = row_number(),
    xmin = (site_number - 1) * 3 + 0.5,
    xmax = site_number * 3 + 0.5) %>%
  filter(site_number %% 2 == 0)

#identify replicates with missing data
missing_samples <- data.frame(
  Location_Replicate = c("LAMP-1", "LAMP-1", "LAMP-2", "LAMP-3"),
  Month = c("November", "December", "December", "December"),
  y = 105)

#assign order of months
#motus4_long_meta$Month <- factor(
  #motus4_long_meta$Month,
  #levels = c("September", "October", "November", "December"))

missing_samples$Month <- factor(
  missing_samples$Month,
  levels = c("September", "October", "November", "December"))


# Create ARG class plot with rectangles in background and no replicate numbers
ARG_class_rect <- ggplot(all_joined,aes(x = Location_Replicate,
                                        y = fragmentCount_prop_eachARG, fill = class)) +
  geom_rect( # Gray rectangles behind alternating sites
    data = site_background, aes(xmin = xmin, xmax = xmax,
                                ymin = -Inf, ymax = Inf),
    inherit.aes = FALSE,fill = "gray90",alpha = 0.5) +
  geom_col(position = "stack") + # Stacked ARG class bars
  geom_text( #add stars where we are missing data
    data = missing_samples,
    aes(x = Location_Replicate, y = 0.005),
    label = "*",
    size = 6,
    inherit.aes = FALSE) +
  labs(x = "Site", y = "Standardized ARG fragment count",
       fill = "ARG Class") + scale_fill_manual(values = ARG_palette) +
  scale_x_discrete( # Display site names only under the middle replicate
    labels = function(x) {
      location <- sub("-.*", "", x)
      replicate <- sub(".*-", "", x)
      ifelse(replicate == "2", location, "")}) +
  facet_wrap(~Month, ncol = 1, nrow = 5) + theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 11),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 12),
    strip.text = element_text(size = 14, face = "bold"))

#combine bar graph and arrow panel
ARG_class_rect <- plot_grid(ARG_class_rect,arrow_plot, ncol = 1, rel_heights = c(1, 0.08), align = "v")

# Display plot
ARG_class_rect

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/ARG_Class_Shaded_Barplot.png",
  plot = ARG_class_rect, width = 10,height = 6, units = "in")

#OPTION 2- HAVE REPLICTAE NUMBERS BELOW EACH

ARG_class_replicates <- ggplot(all_joined, aes(x = Location_Replicate,
      y = fragmentCount_prop_eachARG,fill = class)) + geom_rect(data = site_background,
    aes(xmin = xmin, xmax = xmax,ymin = -Inf, ymax = Inf),
    inherit.aes = FALSE,fill = "gray90",alpha = 0.5) + all_bars +
  labs(x = "Location and replicate",
    y = "Standardized ARG fragment count",
    fill = "ARG Class") +
  scale_fill_manual(values = ARG_palette) +
  scale_x_discrete(
    labels = function(x) {
      location <- sub("-.*", "", x)
      replicate <- sub(".*-", "", x)
      previous_location <- c("", head(location, -1))
      ifelse(
        location == previous_location,
        replicate,
        paste(replicate, location, sep = "\n"))}) +
  facet_wrap(~Month, ncol = 1, nrow = 4) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 11),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 12),
    strip.text = element_text(size = 14, face = "bold")) 

#combine bar graph and arrow panel
ARG_class_replicates <- plot_grid(ARG_class_replicates, arrow_plot, ncol = 1, rel_heights = c(1, 0.08), align = "v")

ARG_class_replicates


#OPTION 3 - VERTICAL LINES BETWEEN SITES WITH SITE REPLICATE NUMBERS
#NO GRAY RECTANGLES
site_breaks <- which(
  sub("-.*", "", levels(factor(all_joined$Location_Replicate))[-1]) !=
    sub("-.*", "", levels(factor(all_joined$Location_Replicate))[-length(levels(factor(all_joined$Location_Replicate)))])) + 0.5

#make plot with vertical dotted lines, site replicate numbers no background rectangles
ARG_class_lines <- ggplot(all_joined, aes(x = Location_Replicate, y = fragmentCount_prop_eachARG,
      fill = class)) + geom_vline(xintercept = site_breaks,linetype = "dotted",
        color = "gray50",linewidth = 0.5) +
  all_bars + labs(x = "Location and replicate",
       y = "Standardized ARG fragment count", fill = "ARG Class") +
  scale_fill_manual(values = ARG_palette) + scale_x_discrete(labels = function(x) {
      location <- sub("-.*", "", x)
      replicate <- sub(".*-", "", x)
      previous_location <- c("", head(location, -1))
      ifelse(
        location == previous_location,
        replicate,
        paste(replicate, location, sep = "\n"))}) +
  facet_wrap(~Month, ncol = 1, nrow = 4) +
  theme_classic() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 11),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 12),
    strip.text = element_text(size = 14, face = "bold")) 

#combine bar graph and arrow panel
ARG_class_lines <- plot_grid(ARG_class_lines,arrow_plot, ncol = 1, rel_heights = c(1, 0.08), align = "v")

ARG_class_lines



#OPTION 4: VERTICAL DOTTED LINES INSTEAD OF SHADED RECTANGLES TO DISTINGUISH SITES
#AND SITE REPLICATE NUMBERS REMOVED
ARG_class_lines2 <- ggplot(all_joined,
  aes(x = Location_Replicate,y = fragmentCount_prop_eachARG,fill = class)) +
  geom_col(position = "stack") +
  geom_vline(xintercept = site_breaks,linetype = "dotted",
    color = "gray50",linewidth = 0.5) +
  labs(x = "Location",y = "Standardized ARG fragment count", fill = "ARG Class") +
  scale_fill_manual(values = ARG_palette) +
  scale_x_discrete( #having it only display the site name under the second replicate
    labels = function(x) {
      location <- sub("-.*", "", x)
      replicate <- sub(".*-", "", x)
      ifelse(replicate == "2", location, "")}) +
  facet_wrap(~Month, ncol = 1, nrow = 4) +
  theme_classic() +
  theme(legend.position = "bottom",
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 11),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 12),
    strip.text = element_text(size = 14, face = "bold"))

#combine bar graph and arrow panel
ARG_class_lines2 <- plot_grid(ARG_class_lines2,arrow_plot, ncol = 1, rel_heights = c(1, 0.08), align = "v")

ARG_class_lines2


#stacked bar plot of Date vs RAW fragment count faceted by site 
ggplot(all_joined, aes(x = Month, y = fragmentCount, fill = class)) + all_bars + 
    labs( x = "Month", y = "Fragment Count",
          fill = "ARG Class") +
    facet_wrap("Location", nrow = 1, ncol = 7) + scale_fill_manual(values = ARG_palette) +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7))

#stacked bar plot of Date vs STANDARDIZED fragment count, faceted by site
ggplot(all_joined, aes(x = Month, y = fragmentCount_prop_eachARG, fill = class)) + all_bars + 
    labs( x = "Month", y = "Standardized Fragment Count",
          fill = "ARG Class") +
    facet_wrap("Location", nrow = 1, ncol = 7) + scale_fill_manual(values = ARG_palette) +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 45, hjust = 1, size = 6)) 

#### ====================================================================== ####
#scatterplots

#point graph of mean fragment count faceted by site, error bars = standard error
ggplot(ARG_summary, aes(x = Month, y = mean_abundance, color = class, group = class)) +
  geom_point(size = 3) + 
  geom_errorbar(aes(ymin = mean_abundance - SE,ymax = mean_abundance + SE),width = 0.2) +
  facet_wrap(~Location, ncol = 1, nrow = 7) +
  theme_classic() + labs(y = "Mean standardized ARG fragment count", color= "ARG class") +
  scale_color_manual(values = ARG_palette) +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.text = element_text(size = 7))


#mean frag count over time by site
ggplot(ARG_summary2, aes(x = Month, y = mean_frags, color = Location, group = Location)) +
  geom_point(size = 2) + labs(y = "Mean fragment count") + 
  geom_errorbar(aes(ymin = mean_frags - sd_frags,ymax = mean_frags + sd_frags),width = 0.2) +
  theme_classic() + scale_color_manual(values = Site_palette)
  
#### ====================================================================== ####
#CHLOROPHYLL GRAPHS 

#scatterplot of standardized fragment count vs log chlorophyll by location
#FOR POSTER
Chlorophyll_scatter <- ggplot(all_joined, aes(x = log(as.numeric(chlorophyll_ug_per_L)), y = as.numeric(fragmentCount_prop_eachARG), color = Location, shape = Shape)) + 
  geom_point(size = 4)  + theme_classic() + scale_shape_manual(values = c(
    "Tidal sites" = 17,  # triangle for salty
    "Nontidal sites" = 16 )) + # circle for fresh
  labs(x = "log Chlorophyll (ug/L)", y = "Standardized ARG fragment count", shape = "Site Type") + 
  scale_color_manual(values = Site_palette) + 
  theme(legend.text = element_text(size = 9), axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14), 
        axis.text.x = element_text(size = 11),
        axis.text.y = element_text(size = 12)) 

#view plot
Chlorophyll_scatter

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/Chlorophyll_scatter.png",
  plot = Chlorophyll_scatter, width = 6,height = 5, units = "in")



#scatterplot of chlorophyll over time, colored by site 
ggplot(chlorophyll_summary, aes(x = Month, y = mean_chlor, color = Location, group = Location)) +
  geom_point(size = 3) + labs(y = "Mean chlorophyll(ug/L)") + 
  geom_errorbar(aes(ymin = mean_chlor - sd_chlor,ymax = mean_chlor + sd_chlor),width = 0.2) +
  theme_classic() + scale_color_manual(values = Site_palette)


#scatterplot of standardized fragment count vs log chlorophyll by class 
ggplot( all_joined, aes(x = log(as.numeric(chlorophyll_ug_per_L)), y = as.numeric(fragmentCount_prop_all), color = class)) + 
  geom_point(size = 2)  + 
  theme_classic() + labs(x = "log Chlorophyll (ug/L))", y = "Standardized Total ARG Fragment Count", color = "ARG class") +
  scale_color_manual(values = ARG_palette) + 
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.text = element_text(size = 7))
#+ geom_smooth(method = "lm", se = TRUE)


#### ====================================================================== ####
#Just CML, JEL data

#create a data table from all_joined for just CML and JEL
CML_JEL <- all_joined %>% 
  filter(Location %in% c("CML", "JEL")) %>% 
  mutate(
    Month = factor(
      month_pull,
      levels = c(9, 10, 11, 12),
      labels = c("September", "October", "November", "December"))) #name the months according to their number

#pull out CML and JEL from monthly means data
CML_JEL_means <- ARG_summary2 %>% 
  filter(Location %in% c("CML", "JEL"))

# Calculate mean temperature for each location and month
temp_summary <- CML_JEL %>%
  group_by(Location, Month) %>%
  summarise(
    mean_temp = mean(as.numeric(temp), na.rm = TRUE),
    .groups = "drop")

# Scaling factor for the secondary axis
count_range <- range(as.numeric(CML_JEL$fragmentCount_prop_all), na.rm = TRUE)
temp_range <- range(temp_summary$mean_temp, na.rm = TRUE)

scale_factor <- diff(count_range) / diff(temp_range)

#plot fragment counts of all sites and temperature as 2nd y axis
ggplot(ARG_summary2, aes(x = Month)) +
  geom_point(
    aes(y = mean_frags, color = Location),
    size = 3) +
  geom_line(
    data = temp_summary,
    aes(
      y = (mean_temp - temp_range[1]) * scale_factor + count_range[1],
      color = Location,
      group = Location),linewidth = 1,linetype = "dashed") +
  scale_y_continuous(
    name = "Mean Standardized Fragment Count",
    sec.axis = sec_axis(
      ~ (. - count_range[1]) / scale_factor + temp_range[1],
      name = "Mean Temperature (C)")) +
  theme_classic() + labs(x = "Month",
    color = "Location") + scale_color_manual(values = Site_palette)


#plot fragment counts of just CML, JEL and temperature as 2nd y axis
ggplot(CML_JEL_means, aes(x = Month)) +
  geom_point(
    aes(y = mean_frags, color = Location),
    size = 3) +
  geom_line(
    data = temp_summary,
    aes(
      y = (mean_temp - temp_range[1]) * scale_factor + count_range[1],
      color = Location,
      group = Location),linewidth = 1,linetype = "dashed") +
  scale_y_continuous(
    name = "Mean Standardized Fragment Count",
    sec.axis = sec_axis(
      ~ (. - count_range[1]) / scale_factor + temp_range[1],
      name = "Mean Temperature (C)")) +
  theme_classic() + labs(x = "Month",
                         color = "Location") + scale_color_manual(values = Site_palette)


#plot of temperature over time at CML and JEL
ggplot(CML_JEL,
       aes(x = Month,
           y = as.numeric(temp),
           color = Location)) +
  geom_point(size = 2) +
  theme_classic() +
  labs(x = "Month", y = "Temperature (C)") + scale_color_manual(values = Site_palette)

#scatterplot of standardized fragment count vs salinity with linear regression line 
ggplot(CML_JEL, aes(x = as.numeric(sal), y = as.numeric(fragmentCount_prop_all), color = Location)) +
  geom_point(size = 2) +
  theme_classic() + labs(x = "Salinity (ppt)", y = "Standardized Total Fragment Count") + 
  scale_color_manual(values = Site_palette)
  #+ geom_smooth(method = "lm", color = "black", se = TRUE) 

#scatterplot of standardized fragment count vs temperature by site  with linear regression line 
ggplot(CML_JEL, aes(x = as.numeric(temp), y = as.numeric(fragmentCount_prop_all), color = Location)) + 
  geom_point(size = 2) +
  theme_classic() + labs(x = "Temperature (°C)", y = "Standardized Total Fragment Count") + 
  scale_color_manual(values = Site_palette)
  #+ geom_smooth(method = "lm", color = "black", se = TRUE)

#scatterplot of standardized fragment count vs temperature by class with linear regression line 
ggplot(CML_JEL, aes(x = as.numeric(temp), y = as.numeric(fragmentCount_prop_all), color = class)) + 
  geom_point(size = 2) +
  theme_classic() + labs(x = "Temperature (°C)", y = "Standardized Total Fragment Count")  + 
  scale_color_manual(values = ARG_palette)
  #+ geom_smooth(method = "lm", se = TRUE)

#### ====================================================================== ####
#PCoA PLOTS

#BY LOCATION

#reshape data
arg_matrix <- all_joined %>%
  select(sampleid, RefSequence, fragmentCount_prop_eachARG) %>%
  pivot_wider(
    names_from = RefSequence,
    values_from = fragmentCount_prop_eachARG,
    values_fill = 0)

#values_fn = sum, #sum values within each ARG class  

# Remove sample ID from the abundance matrix
arg_abundance <- arg_matrix %>%
  column_to_rownames("sampleid")

# Calculate Bray-Curtis distance
arg_dist <- vegdist(arg_abundance, method = "bray")

# PCoA 
pcoa <- cmdscale(arg_dist, eig = TRUE, k = 2)

#get the PCoA coordinates
pcoa_points <- as.data.frame(pcoa$points)

colnames(pcoa_points) <- c("PCoA1", "PCoA2")

pcoa_points$sampleid <- rownames(pcoa_points)

#add in location and month data
pcoa_points <- pcoa_points %>%
  left_join(
    all_joined %>%
      mutate(sampleid = as.character(sampleid)) %>%
      select(sampleid, Location) %>%
      distinct(),
    by = "sampleid") %>%
  left_join(
    all_joined %>%
      mutate(sampleid = as.character(sampleid)) %>%
      select(sampleid, Month) %>%
      distinct(),
    by = "sampleid")

#group the locations based on fresh vs salty
pcoa_points <- pcoa_points %>% 
  mutate(
    Shape = case_when(
      Location %in% c("CML", "JEL", "HILT", "NBL") ~ "Tidal sites",
      Location %in% c("WIS", "LAMP", "MAIN") ~ "Nontidal sites"))


#calculate % variation explained by each axis
eig_percent <- pcoa$eig / sum(pcoa$eig) * 100


PCoA1_percent <- round(eig_percent[1], 1)
PCoA2_percent <- round(eig_percent[2], 1)

#plot PCoA by Location
#no ellipses
ggplot(pcoa_points, aes(x = PCoA1, y = PCoA2, color = Location, shape = Shape)) + #shapes based on salinity group
  geom_point(size = 6) + scale_shape_manual(values = c(
      "Tidal sites" = 17,  # triangle for salty
      "Nontidal sites" = 16)) + # circle for fresh
  theme_classic() +labs(
    x = paste0("PCoA Axis 1 (", PCoA1_percent, "%)"),
    y = paste0("PCoA Axis 2 (", PCoA2_percent, "%)"),
    color = "Location",  shape = "Site Type") + theme_classic() + 
  scale_color_manual(values = Site_palette) + xlim(-0.75, 1) + ylim(-1, 1.75) +
  theme(legend.text = element_text(size = 9), axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14), axis.text.x = element_text(size = 11),
        axis.text.y = element_text(size = 12)) 

#plot PCoA by Location (all samples)
#with ellipses based on tidal vs nontidal
ggplot(pcoa_points, aes(x = PCoA1, y = PCoA2, color = Location, shape = Shape)) + #shapes based on salinity group
  geom_point(size = 6) + scale_shape_manual(values = c(
    "Tidal sites" = 17,  # triangle for salty
    "Nontidal sites" = 16)) +  # circle for fresh
  theme_classic() +
  labs(
    x = paste0("PCoA Axis 1 (", PCoA1_percent, "%)"),
    y = paste0("PCoA Axis 2 (", PCoA2_percent, "%)"),
    color = "Location",  shape = "Site Type") + theme_classic() + 
  scale_color_manual(values = Site_palette) + xlim(-0.75, 1) + ylim(-1, 1.75) +
  theme(legend.text = element_text(size = 9), axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14), axis.text.x = element_text(size = 11),
        axis.text.y = element_text(size = 12)) + stat_ellipse(size = 1)

#plot PCoA by Location (all samples)
#with ellipses by saltiness 
#FOR POSTER
All_pcoa <- ggplot(pcoa_points, aes(x = PCoA1, y = PCoA2)) +
  # Points colored by location, shaped by tidal status
  geom_point(aes(color = Location, shape = Shape), size = 8) +
  scale_shape_manual(
    name = "Site Type",
    values = c(
      "Tidal sites" = 17,
      "Nontidal sites" = 16)) + # Color scale for locations
  scale_color_manual(
    name = "Location",
    values = Site_palette) + # Start a separate color scale for ellipses
  ggnewscale::new_scale_color() + stat_ellipse( # Ellipses colored by tidal status
    aes(color = Shape, group = Shape),
    linewidth = 1.5) + scale_color_manual(
    name = "Ellipses",values = c(
      "Tidal sites" = "blue",
      "Nontidal sites" = "cyan")) + theme_classic() +
  labs(x = paste0("PCoA Axis 1 (", PCoA1_percent, "%)"),
    y = paste0("PCoA Axis 2 (", PCoA2_percent, "%)")) +
  xlim(-0.75, 1) + ylim(-1.5, 1.2) + theme(
    legend.text = element_text(size = 9),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 12),
    legend.position = "right")

All_pcoa

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/All_pcoa.png",
  plot = All_pcoa, width = 5,height = 3, units = "in")

#make same all_pcoa but with shaded ellipses
All_pcoa_shaded <- ggplot(pcoa_points, aes(x = PCoA1, y = PCoA2)) +
  stat_ellipse(aes(color = Shape, fill = Shape,group = Shape), # Ellipses first  so they go behind the points
    geom = "polygon", alpha = 0.15, linewidth = 1.5, level = 0.95) +
  scale_color_manual(name = "Ellipses",values = c(
      "Tidal sites" = "lightblue","Nontidal sites" = "pink")) +
  scale_fill_manual(name = "Ellipses",
    values = c("Tidal sites" = "lightblue", "Nontidal sites" = "pink")) +
  ggnewscale::new_scale_color() +
  geom_point(aes(color = Location, shape = Shape),size = 6) +
  scale_shape_manual(name = "Site Type", values = c(
      "Tidal sites" = 17,"Nontidal sites" = 16)) +
  scale_color_manual(name = "Location",
    values = Site_palette) + theme_classic() +
  labs(x = paste0("PCoA Axis 1 (", PCoA1_percent, "%)"),
       y = paste0("PCoA Axis 2 (", PCoA2_percent, "%)")) +
  xlim(-0.6, .9) + ylim(-1.2, 1.2) + theme(
    legend.text = element_text(size = 9),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 12),
    legend.position = "right")

All_pcoa_shaded

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/All_ARG_Site_pcoa.png",
  plot = All_pcoa_shaded, width = 6, height = 5, units = "in")

#PERMNOVA test for differences tidal vs nontidal
adonis2(arg_dist ~ Shape, data = pcoa_points, permutations = 999)
#Tidal status explained 42.72% of the variation in ARG composition 
#(PERMANOVA, pseudo-F = 9.185, R² = 0.4272, p = 0.001, 999 permutations)


#PERMNOVA test for location differences 
adonis2(arg_dist ~ Location, data = pcoa_points, permutations = 999)
#Location explained 64% of the variation in ARG composition 
#(PERMANOVA, pseudo-F = 9.185, R² = 0.64, p = 0.001, 999 permutations)

#pairwise PERMANOVA  to see which locations differ
# Get all unique location combinations
location_pairs <- combn(unique(pcoa_points$Location),2,simplify = FALSE)

# Convert distance matrix to a matrix
arg_dist_matrix <- as.matrix(arg_dist)

# Run pairwise PERMANOVA
pairwise_ARG_location <- map_dfr(location_pairs, function(pair) {
  
# Identify samples belonging to the two locations
keep <- pcoa_points$Location %in% pair
  
# Subset distance matrix and metadata
sub_dist <- as.dist(arg_dist_matrix[keep, keep])
sub_metadata <- pcoa_points[keep, ]
  
# Run PERMANOVA
result <- adonis2(sub_dist ~ Location,data = sub_metadata,
    permutations = 999)
  
# Extract results
data.frame(Location1 = pair[1],Location2 = pair[2],R2 = result$R2[1],
    F = result$F[1],p = result$`Pr(>F)`[1])})

# Adjust p-values for multiple comparisons
pairwise_ARG_location <- pairwise_ARG_location %>%
  mutate(p_adjusted = p.adjust(p, method = "BH")) %>%
  arrange(p_adjusted)

# View results
pairwise_ARG_location



location_month <- adonis2(arg_dist ~ Location + Month, data = pcoa_points, permutations = 999, by = "terms")
location_month
#both are significant

#plot PCoA by month

Month_pcoa <- ggplot(pcoa_points, aes(x = PCoA1, y = PCoA2)) +
  stat_ellipse(aes(x = PCoA1, y = PCoA2,  # Shaded ellipses by month
    fill = Month, color = Month, group = Month),
  geom = "polygon", alpha = 0.15, linewidth = 1, level = 0.95) +
  geom_point(aes(color = Month, shape = Shape), size = 6) + # Points colored by month and shaped by tidal status
  labs(x = paste0("PCoA Axis 1 (", PCoA1_percent, "%)"),
    y = paste0("PCoA Axis 2 (", PCoA2_percent, "%)"),
    color = "Month", fill = "Month", shape = "Site Type") +
  theme_classic() +
  scale_color_manual(values = Month_palette) +
  scale_fill_manual(values = Month_palette) +
  scale_shape_manual(values = c(16, 17)) +
  xlim(-1.5, 1.5) + ylim(-2, 1.8) +
  theme(legend.text = element_text(size = 9),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 12))

# View plot
Month_pcoa

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/All_ARG_Month_pcoa.png",
  plot = Month_pcoa, width = 6, height = 5, units = "in")


#PERMNOVA test 
adonis2(arg_dist ~ Month, data = pcoa_points, permutations = 999)
#month explained 25.4% of the variation in ARG composition 
#(PERMANOVA, pseudo-F = 3.8639, R² = 0.254, p = 0.002, 999 permutations)
#at leats one month is signigicantly different

#figure out which months are different with pairwise PERMANOVA:
month_comparisons_ARG <- combn(unique(pcoa_points$Month),2,simplify = FALSE)

pairwise_month_ARG <- purrr::map_dfr(
  month_comparisons_ARG,
  function(months) {
    keep <- pcoa_points$Month %in% months
    dist_subset <- as.dist(
      as.matrix(arg_dist)[keep, keep])
    metadata_subset <- pcoa_points[keep, ]
    result <- adonis2(
      dist_subset ~ Month,
      data = metadata_subset,
      permutations = 999)
    tibble(
      Month1 = as.character(months[1]),
      Month2 = as.character(months[2]),
      R2 = result$R2[1],
      F_value = result$F[1],
      p_value = result$`Pr(>F)`[1])})

pairwise_month_ARG <- pairwise_month_ARG %>%
  mutate(
    p_adjusted = p.adjust(p_value, method = "BH"))

pairwise_month_ARG

#PCoA for salty sites

#create a data table from all_joined for just CML, JEL, HILT, NBL
salty <- all_joined %>% 
  filter(Location %in% c("CML", "JEL", "HILT", "NBL"))

#reshape data
arg_matrix_salty <- salty %>%
  select(sampleid, RefSequence, fragmentCount_prop_eachARG) %>%
  pivot_wider(
    names_from = RefSequence,
    values_from = fragmentCount_prop_eachARG,
    values_fill = 0)

# Remove sample ID from the abundance matrix
arg_abundance_salty <- arg_matrix_salty %>%
  column_to_rownames("sampleid")

# Calculate Bray-Curtis distance
arg_dist_salty <- vegdist(arg_abundance_salty, method = "bray")

# PCoA 
pcoa_salty <- cmdscale(arg_dist_salty, eig = TRUE, k = 2)

#get the PCoA coordinates
pcoa_points_salty <- as.data.frame(pcoa_salty$points)

colnames(pcoa_points_salty) <- c("PCoA1", "PCoA2")


pcoa_points_salty$sampleid <- rownames(pcoa_points_salty)

#add in location and month data
pcoa_points_salty <- pcoa_points_salty %>%
  left_join(
    salty %>%
      mutate(sampleid = as.character(sampleid)) %>%
      select(sampleid, Location) %>%
      distinct(),
    by = "sampleid") %>%
  left_join(
    salty %>%
      mutate(sampleid = as.character(sampleid)) %>%
      select(sampleid, Month) %>%
      distinct(),
    by = "sampleid")


#calculate % variation explained by each axis
eig_percent_salty <- pcoa_salty$eig / sum(pcoa_salty$eig) * 100

PCoA1_percent_salty <- round(eig_percent_salty[1], 1)
PCoA2_percent_salty <- round(eig_percent_salty[2], 1)

#plot salty PCoA by Location
Salty_pcoa_location <- ggplot(pcoa_points_salty, aes(x = PCoA1, y = PCoA2, color = Location)) + 
  stat_ellipse(aes(color = Location, fill = Location, group = Location),
  geom = "polygon", alpha = 0.15, linewidth = 1.2,level = 0.9) +  
  geom_point(size = 6) + theme_classic() +
  labs(title = "A. Tidal sites", 
    x = paste0("PCoA Axis 1 (", PCoA1_percent_salty, "%)"),
    y = paste0("PCoA Axis 2 (", PCoA2_percent_salty, "%)"),
    color = "Location")  + theme_classic() +
  scale_color_manual(values = Site_palette) + scale_fill_manual(values = Site_palette) + 
  xlim(-1.5, 1) + ylim(-0.75, 0.75) + 
  theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
        axis.title = element_text(size = 14), strip.text = element_text(size = 14),
        legend.position = "bottom")

Salty_pcoa_location

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/Salty_pcoa_location.png",
  plot = Salty_pcoa_location, width = 12,height = 10, units = "in")



#plot salty pcoa by month
Salty_pcoa_month <- ggplot(pcoa_points_salty, aes(x = PCoA1, y = PCoA2, color = Month)) +
  geom_point(size = 4) +
  theme_classic() +
  labs(title= "Saltwater sites",
    x = paste0("PCoA Axis 1 (", PCoA1_percent_salty, "%)"),
    y = paste0("PCoA Axis 2 (", PCoA2_percent_salty, "%)"),
    color = "Month") + stat_ellipse() + theme_classic() +scale_color_manual(values = Month_palette) + xlim(-2, 1.5) + ylim(-2, 1.5)

Salty_pcoa_month

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/Salty_pcoa_month.png",
  plot = Salty_pcoa_month, width = 12,height = 10, units = "in")


#PCoA for fresh sites 

#create a data table from all_joined for just LAMP, WIS, MAIN
fresh <- all_joined %>% 
  filter(Location %in% c("LAMP", "WIS", "MAIN"))

#remove NAs
fresh <- fresh[!is.na(fresh$class), ]


#reshape data
arg_matrix_fresh <- fresh %>%
  select(sampleid, RefSequence, fragmentCount_prop_eachARG) %>%
  pivot_wider(
    names_from = RefSequence,
    values_from = fragmentCount_prop_eachARG,
    values_fill = 0)

# Remove sample ID from the abundance matrix
arg_abundance_fresh <- arg_matrix_fresh %>%
  column_to_rownames("sampleid")

# Calculate Bray-Curtis distance
arg_dist_fresh <- vegdist(arg_abundance_fresh, method = "bray")

# PCoA 
pcoa_fresh <- cmdscale(arg_dist_fresh, eig = TRUE, k = 2)

#get the PCoA coordinates
pcoa_points_fresh <- as.data.frame(pcoa_fresh$points)

colnames(pcoa_points_fresh) <- c("PCoA1", "PCoA2")


pcoa_points_fresh$sampleid <- rownames(pcoa_points_fresh)


#add in location and month data
pcoa_points_fresh <- pcoa_points_fresh %>%
  left_join(
    fresh %>%
      mutate(sampleid = as.character(sampleid)) %>%
      select(sampleid, Location) %>%
      distinct(),
    by = "sampleid") %>%
  left_join(
    fresh %>%
      mutate(sampleid = as.character(sampleid)) %>%
      select(sampleid, Month) %>%
      distinct(),
    by = "sampleid")


#calcualte % variation explained by each axis
eig_percent_fresh <- pcoa_fresh$eig / sum(pcoa_fresh$eig) * 100

PCoA1_percent_fresh <- round(eig_percent_fresh[1], 1)
PCoA2_percent_fresh <- round(eig_percent_fresh[2], 1)

#plot fresh PCoA by Location
Fresh_pcoa_location <- ggplot(pcoa_points_fresh, aes(x = PCoA1, y = PCoA2, color = Location)) +
  stat_ellipse(
    aes(color = Location, fill = Location, group = Location),
    geom = "polygon",
    alpha = 0.15,
    linewidth = 1.2,
    level = 0.9) +
  geom_point(size = 6) +theme_classic() +
  labs(title= "B. Nontidal sites",
    x = paste0("PCoA Axis 1 (", PCoA1_percent_fresh, "%)"),
    y = paste0("PCoA Axis 2 (", PCoA2_percent_fresh, "%)"),
    color = "Location")  + theme_classic() +
  scale_color_manual(values = Site_palette) + scale_fill_manual(values = Site_palette) +
  xlim(-1, .8) + ylim(-0.2, 0.15) + 
  theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
        axis.title = element_text(size = 14), strip.text = element_text(size = 14),
        legend.position = "bottom")

Fresh_pcoa_location

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/Nontidal_pcoa_location.png",
  plot = Fresh_pcoa_location, width = 12,height = 8, units = "in")

#combine tidal and nontidal ARG pcoas
pcoa_ARG_tidal_nontidal <- Salty_pcoa_location + Fresh_pcoa_location +
  plot_layout(ncol = 2)

#view combined plot
pcoa_ARG_tidal_nontidal

#save combined plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/pcoa_ARG_tidal_nontidal.png",
  plot = pcoa_ARG_tidal_nontidal, width = 10, height = 5, units = "in")


#plot fresh pcoa by month
Fresh_pcoa_month <- ggplot(pcoa_points_fresh, aes(x = PCoA1, y = PCoA2, color = Month)) +
  geom_point(size = 4) +
  theme_classic() +
  labs(title= "Freshwater sites",
    x = paste0("PCoA Axis 1 (", PCoA1_percent_fresh, "%)"),
    y = paste0("PCoA Axis 2 (", PCoA2_percent_fresh, "%)"),
    color = "Month") + stat_ellipse() + theme_classic() +
  scale_color_manual(values = Month_palette) + xlim(-2, 1.5) + ylim(-2, 1.5)

Fresh_pcoa_month

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/Fresh_pcoa_month.png",
  plot = Fresh_pcoa_month, width = 12,height = 10, units = "in")



#### ====================================================================== ####
#TABLES

#MAKING TABLE SUMMARY, GROUPED BY MONTH AND LOCATION, FOR ARGS DETECTED

# Complete sample metadata, including samples with no ARGs
sample_metadata <- weekly_metadata %>%
  select(sampleid, Month, Location) %>%
  distinct()

# Sum mOTU fragments across all samples
mOTU_by_group <- sample_metadata %>%
  left_join(mOTU_fragment_sums, by = "sampleid") %>%
  group_by(Month, Location) %>%
  summarise(
    sum_mOTU_fragmentCount = sum(
      sum_mOTU_fragmentCount, na.rm = TRUE),
    .groups = "drop")

# Sum PANRES fragments across samples
panres_by_group <- sample_metadata %>%
  left_join(panres_fragment_sums, by = "sampleid") %>%
  group_by(Month, Location) %>%
  summarise(
    sum_panres_fragmentCount = sum(
      sum_panres_fragmentCount, na.rm = TRUE),.groups = "drop")

# Summarize ARG classes detected
ARG_classes_by_group <- all_joined %>%
  group_by(Month, Location) %>%
  summarise(
    `# ARG classes detected` = n_distinct(
      class[!is.na(class)]),
    `ARG classes detected` = paste(
      sort(unique(na.omit(class))),
      collapse = ", "),.groups = "drop")

# Combine into a complete table
ARG_summary_table <- crossing(
  Month = unique(sample_metadata$Month),
  Location = unique(sample_metadata$Location)) %>%
  left_join(ARG_classes_by_group, by = c("Month", "Location")) %>%
  left_join(panres_by_group, by = c("Month", "Location")) %>%
  left_join(mOTU_by_group, by = c("Month", "Location")) %>%
  mutate(
    `# ARG classes detected` = replace_na(
      `# ARG classes detected`, 0L),
    `ARG classes detected` = replace_na(
      `ARG classes detected`, ""),
    sum_panres_fragmentCount = replace_na(
      sum_panres_fragmentCount, 0),
    sum_mOTU_fragmentCount = replace_na(
      sum_mOTU_fragmentCount, 0)) %>%
  select(
    Month,
    Location,
    `# ARG classes detected`,
    `ARG classes detected`,
    sum_panres_fragmentCount,
    sum_mOTU_fragmentCount) %>%
  arrange(Month, Location)

ARG_summary_table

#export table to excel
write_xlsx(ARG_summary_table,"ARG_summary_table.xlsx")


#### ====================================================================== ####
#mOTUs4 BACTERIAL TAXONOMY DATA

#ran the filtered reads through the mOTU piepline

#load in and concat all of the .mOTUs4 files that I downloaded from premise using filezilla
#these are the microbial taxonomic output files from motu pipeline

motus4_input_directory <- "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/raw_data/mOTUs4_files" # file path


list.files(motus4_input_directory, recursive = TRUE)

motus4_file_pattern <- "\\.mOTUs4"


motus4_files <- list.files(motus4_input_directory,
                           pattern = motus4_file_pattern,
                           full.names = TRUE,
                           recursive = TRUE)

#Extract sample IDs from filenames
motus4_file_names <- gsub(
  motus4_file_pattern,"",basename(motus4_files))


#Name the file vector with sample IDs
names(motus4_files) <- motus4_file_names

#Check files and sample IDs
motus4_files

#chech how many files were loaded
length(motus4_files)


#View sample IDs
names(motus4_files)

#read in each file 

motus4_list <- lapply(names(motus4_files), function(sample) {
  
  # Read file, skipping the metadata line
  dt <- fread(motus4_files[[sample]], skip = 1)
  
  # Rename columns
  setnames(dt, c("mOTU", "Taxonomy", sample))
  
  # Make sure abundance is numeric
  dt[, (sample) := as.numeric(get(sample))]
  
  dt
})

# Name each list element by sample ID
names(motus4_list) <- names(motus4_files)

#merge all samples
motus4_combined <- Reduce(
  function(x, y) merge(
    x, y,
    by = c("mOTU", "Taxonomy"),
    all = TRUE,
    sort = FALSE), motus4_list)

#remove extra header row
motus4_combined <- motus4_combined[-1, ]

sample_columns <- setdiff(names(motus4_combined), c("mOTU", "Taxonomy"))

#replace missing values with zeros
motus4_combined[,(sample_columns) := lapply(.SD, function(x) {
    x[is.na(x)] <- 0
    x}),.SDcols = sample_columns]

#check on new table
#Dimensions
dim(motus4_combined)

#First few rows
head(motus4_combined)

#Number of unique mOTUs
uniqueN(motus4_combined$mOTU)

#Number of sample columns
length(sample_columns)

#Check for remaining NAs in abundance columns
colSums(is.na(motus4_combined[, ..sample_columns]))

#Check sample abundance totals
colSums(motus4_combined[, ..sample_columns])


#note: there are no mitochondria or chloroplasts 

#### ====================================================================== ####
#BARGRAPH MOTUS4 (MICROBIAL TAXONOMY) DATA

#reshape data from wide to long format
motus4_long <- melt(motus4_combined, id.vars = c("mOTU", "Taxonomy"),
  variable.name = "SampleID", value.name = "Abundance")

#rename column 3
names(motus4_long)[3] <- "sampleid"


#convert sampleid columns to characters 
motus4_long$sampleid <- as.character(motus4_long$sampleid)

weekly_metadata$sampleid <- as.character(weekly_metadata$sampleid)

#join in metadata using sampleid
motus4_long_meta <- motus4_long %>%
  left_join(weekly_metadata, by = "sampleid")

#check what sample ids are in weekly_metadata but not motus4_long
#377 was unable to be sequenced which is a LAMP November sample
setdiff(weekly_metadata$sampleid, motus4_long$sampleid)

#remove anything that is unclassified
motus4_long_meta <- motus4_long_meta %>%
  filter(Taxonomy != "d__;p___A;c__;o__;f__;g__;s__")

#make a class-level stacked bar graph,
#where each bar represents one sample and each color represents a bacterial class

#get bacterial classes
motus4_long_meta[, Class := sub(".*c__([^;]+).*", "\\1", Taxonomy)]

#calculate relative abundance
motus4_long_meta[, RelativeAbundance := 
              Abundance / sum(Abundance),
            by = sampleid]

# Group rare classes representing less than 1% into "Other"
class_abundance <- motus4_long_meta[, .(
  Total = sum(Abundance)), by = Class]
class_abundance[, Proportion := Total / sum(Total)]
motus4_long_meta[, Class_grouped :=
                   ifelse(Class %in% class_abundance[Proportion < 0.01, Class],
                          "Other", Class)]


#set the order of the locations 
motus4_long_meta$Location <- factor(
  motus4_long_meta$Location,
  levels = c("MAIN", "LAMP", "WIS", "NBL", "JEL", "HILT", "CML")) 

# See which classes are present
unique(motus4_long_meta$Class_grouped)

#assign color blind friendly colors
class_colors <- c(
  "#0072B2", 
  "#D55E00",
  "#E69F00",
  "#CC79A7",
  "#009E73",
  "#F0E442",
  "#56B4E9",
  "#BDBDBD",
  "brown",
  "blue")




#bar graph with replicates stacked on each other
ggplot(motus4_long_meta,aes(x = Location, y = RelativeAbundance * 100,
                         fill = Class_grouped,)) + geom_bar(stat = "identity") +
  facet_wrap(~Month, ncol = 1) +
  labs(x = "Location", y = "Relative abundance (%)",
    fill = "Bacterial Class") + theme_classic() +
  theme(axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    strip.text = element_text(size = 14),
    legend.position = "bottom") +
  scale_fill_manual(values = class_colors)


#now unstack the replicates

# Set location and replicate order
location_order <- c("MAIN", "LAMP", "WIS", "NBL",
                    "JEL", "HILT", "CML")

replicate_order <- c("1", "2", "3")

# Create correct x-axis order
correct_order <- unlist(
  lapply(location_order, function(loc) {
    paste(loc, replicate_order, sep = "-")}))

# Create location-replicate variable
motus4_long_meta <- motus4_long_meta %>%
  mutate(Location = factor(Location, levels = location_order),
    DNA_Number = factor(DNA_Number, levels = replicate_order),
    Location_Replicate = factor(
      paste(Location, DNA_Number, sep = "-"),
      levels = correct_order))


#identify replicates with missing data
missing_samples <- data.frame(
  Location_Replicate = c("LAMP-1", "LAMP-1", "LAMP-2", "LAMP-3"),
  Month = c("November", "December", "December", "December"),
  y = 105)

#assign order of months
motus4_long_meta$Month <- factor(
  motus4_long_meta$Month,
  levels = c("September", "October", "November", "December"))

missing_samples$Month <- factor(
  missing_samples$Month,
  levels = c("September", "October", "November", "December"))

#graph of bacteria class with replicates next to each other
class_taxa <- ggplot(motus4_long_meta,
                     aes(x = Location_Replicate,
                         y = RelativeAbundance * 100,
                         fill = Class_grouped)) +
  geom_col() + geom_text( #add stars to replicates with missing data
    data = missing_samples,
    aes(x = Location_Replicate, y = 15),
    label = "*",
    size = 6,
    inherit.aes = FALSE
  ) +
  facet_wrap(~Month, ncol = 1) +
  labs(x = "Location", 
       y = "Relative abundance (%)",
       fill = "Bacterial Class") +
  scale_x_discrete(
    labels = function(x) {
      location <- sub("-.*", "", x)
      replicate <- sub(".*-", "", x)
      ifelse(replicate == "2", location, "")
    }) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 12),
    axis.title.y = element_text(size = 14),
    strip.text = element_text(size = 14),
    legend.position = "bottom"
  ) +scale_fill_manual(values = class_colors)

# Display graph
class_taxa

#combine stacked bar graph and salinity arrow
class_plot <- plot_grid(
  class_taxa, arrow_plot,ncol = 1, rel_heights = c(1, 0.08),align = "v")

class_plot

#save as png
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/Bacteria_Class_Barplot.png",
  plot = class_plot, width = 9, height = 7, units = "in")

#save as pdf
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/Bacteria_Class_Barplot.pdf",
  plot = class_plot, width = 9, height = 7, units = "in")



#create summary table of mean relative abundance (%) for each bacterial class, by location and month

#add together the abundances of all taxa belonging to the same bacterial class within each replicate
#then calculate the mean and standard deviation across replicates
class_abundance_summary <- motus4_long_meta %>%
  group_by(Month, Location, Location_Replicate, Class_grouped) %>%
  summarise(
    Replicate_abundance = sum(RelativeAbundance * 100, na.rm = TRUE),
    .groups = "drop") %>%
  group_by(Month, Location, Class_grouped) %>%
  summarise(
    Mean_abundance = mean(Replicate_abundance, na.rm = TRUE),
    SD = sd(Replicate_abundance, na.rm = TRUE),
    .groups = "drop")



#create wide summary table where each bacterial class gets its own column.
class_abundance_wide <- class_abundance_summary %>%
  select(Month, Location, Class_grouped, Mean_abundance) %>%
  pivot_wider(
    names_from = Class_grouped,
    values_from = Mean_abundance,
    values_fill = 0)


#export both tables to excel
write_xlsx(
  list(
    Summary_Long = class_abundance_summary,
    Summary_Wide = class_abundance_wide),
  "Bacterial_Class_Abundance.xlsx")



#MAKE SAME GRAPH BUT BY FAMILY INSTEAD OF CLASS

# Extract family from taxonomy
motus4_long_meta[, Family := sub(".*f__([^;]+).*", "\\1", Taxonomy)]

#calculate relative abundances
motus4_long_meta[, RelativeAbundance := 
                   Abundance / sum(Abundance),
                 by = sampleid]

# Calculate total abundance of each family
family_abundance <- motus4_long_meta[, .(
  Total = sum(Abundance)), by = Family]

family_abundance[, Proportion := Total / sum(Total)]

# Group families representing less than 1% into Other
motus4_long_meta[, Family_grouped :=
                   ifelse(Family %in% family_abundance[Proportion < 0.01, Family],
                          "Other", Family)]

# See which families are present
unique(motus4_long_meta$Family_grouped)

#Assign color-blind-friendly colors
family_colors <- c(
  "#666666",
  "#BDBDBD",
  "#88CCEE",
  "#E69F00",
  "#332288",
  "#117733",
  "#D55E00",
  "brown",
  "#DDCC77",
  "#999933",
  "#009E73",
  "#AA4499",
  "#44AA99",
  "#882255", 
  "#0072B2",
  "#CC79A7",
  "yellow",
  "orange4", 
  "blue")

# Make stacked bar by month
ggplot(motus4_long_meta, aes(x = Location, y = RelativeAbundance * 100,
           fill = Family_grouped)) + geom_bar(stat = "identity") +
  facet_wrap(~Month, ncol = 1) +
  labs(x = "Location",y = "Relative abundance (%)", fill = "Bacterial Family") +
  theme_classic() +theme(
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    strip.text = element_text(size = 14),
    legend.position = "bottom") +
  scale_fill_manual(values = family_colors) 


#plot with replicates next to each other instead of stacked
family_taxa <- ggplot(motus4_long_meta,
                      aes(x = Location_Replicate,
                          y = RelativeAbundance * 100,
                          fill = Family_grouped)) + geom_col() +
  geom_text( #add stars to replicates with missing data
    data = missing_samples,
    aes(x = Location_Replicate, y = 15),
    label = "*",size = 6, inherit.aes = FALSE) +  
  facet_wrap(~Month, ncol = 1) +
  labs(x = "Location",y = "Relative abundance (%)",
    fill = "Bacterial Family") +
  scale_x_discrete(
    labels = function(x) {
      location <- sub("-.*", "", x)
      replicate <- sub(".*-", "", x)
      ifelse(replicate == "2", location, "")
    }) + theme_classic() +
  theme(
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 12),
    axis.title.y = element_text(size = 14),
    strip.text = element_text(size = 14),
    legend.position = "bottom") + 
  scale_fill_manual(values = family_colors)

family_taxa

#combine stacked bar graph and salinity arrow
family_plot <- plot_grid(
  family_taxa, arrow_plot,ncol = 1, rel_heights = c(1, 0.08),align = "v")

family_plot

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/Bacteria_Family_Barplot.png",
  plot = family_plot, width = 9,height = 7, units = "in")

#create summary table of mean relative abundance (%) for each bacterial Family, by location and month

#add together the abundances of all taxa belonging to the same bacterial Family within each replicate
#then calculate the mean and standard deviation across replicates
family_abundance_summary <- motus4_long_meta %>%
  group_by(Month, Location, Location_Replicate, Family_grouped) %>%
  summarise(
    Replicate_abundance = sum(RelativeAbundance * 100, na.rm = TRUE),
    .groups = "drop") %>%
  group_by(Month, Location, Family_grouped) %>%
  summarise(
    Mean_abundance = mean(Replicate_abundance, na.rm = TRUE),
    SD = sd(Replicate_abundance, na.rm = TRUE),
    .groups = "drop")


#create wide summary table where each bacterial Family gets its own column.
family_abundance_wide <- family_abundance_summary %>%
  select(Month, Location, Family_grouped, Mean_abundance) %>%
  pivot_wider(
    names_from = Family_grouped,
    values_from = Mean_abundance,
    values_fill = 0)


#export both tables to excel
write_xlsx(
  list(
    Summary_Long = family_abundance_summary,
    Summary_Wide = family_abundance_wide),
  "Bacterial_Family_Abundance.xlsx")


#### ====================================================================== ####
#PCOA OF MOTUS4 (MICROBIAL TAXONOMY) DATA with:

#Each point represents one biological sample
#Samples are grouped by tidal vs nontidal
#Points are colored by site
#Different shapes represent tidal vs nontidal
#95% confidence ellipses surround each salinity group

# Extract family from taxonomy
family_data <- motus4_long_meta %>%
  mutate(Family = sub(".*f__([^;]+).*", "\\1", Taxonomy))

# Sum abundance by family within each sample
family_abundance <- family_data %>%
  group_by(sampleid, Family) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop")

#convert family abundance data to wide format
family_wide <- family_abundance %>%
  pivot_wider(names_from = Family, values_from = Abundance, values_fill = 0)

# Convert to matrix
family_matrix <- family_wide %>%
  column_to_rownames("sampleid") %>%
  as.matrix()

# Calculate Bray-Curtis dissimilarity
bray_dist_family <- vegdist(family_matrix, method = "bray")

# Perform PCoA
pcoa_family <- cmdscale(bray_dist_family, k = 2, eig = TRUE, add = TRUE)

# Calculate percentage of variation explained
variance_family <- pcoa_family$eig /
  sum(pcoa_family$eig[pcoa_family$eig > 0]) * 100

# Create plotting dataframe
pcoa_data_family <- as.data.frame(pcoa_family$points)

colnames(pcoa_data_family) <- c("PCoA1", "PCoA2")

pcoa_data_family$sampleid <- rownames(pcoa_data_family)

pcoa_data_family$PCoA1 <- as.numeric(pcoa_data_family$PCoA1)
pcoa_data_family$PCoA2 <- as.numeric(pcoa_data_family$PCoA2)

#add in sample and site metadata

#group sites based on tidal and nontidal
weekly_metadata <- weekly_metadata %>%
  mutate(
    Site_type = case_when(
      Location %in% c("CML", "JEL", "HILT", "NBL") ~ "Tidal",
      Location %in% c("WIS", "MAIN", "LAMP") ~ "Nontidal"))

#join in metadata
pcoa_data_family <- pcoa_data_family %>%
  left_join(
    weekly_metadata %>%
      select(sampleid, Location, Month, Site_type),by = "sampleid")

#create PCoA plot
pcoa_plot_family <- ggplot(pcoa_data_family, aes(x = PCoA1, y = PCoA2)) +
  stat_ellipse(aes(color = Site_type, fill = Site_type, group = Site_type),
               geom = "polygon",alpha = 0.15,linewidth = 1.5,level = 0.9) +
  scale_color_manual(name = "Location",values = Site_palette) + # Color scale for locations
  scale_color_manual(name = "Ellipses",values = c(
      "Tidal" = "lightblue", "Nontidal" = "pink")) +
  scale_fill_manual(name = "Ellipses",values = c(
      "Tidal" = "lightblue","Nontidal" = "pink")) +
  ggnewscale::new_scale_color() +   #start new color scale
  geom_point( # Points colored by location, shaped by tidal status, added after ellipses to be in front
        aes(color = Location, shape = Site_type), 
        size = 8) +scale_shape_manual(name = "Site Type", values = c(
          "Tidal" = 17, "Nontidal" = 16)) + 
  scale_shape_manual(name = "Site Type",
    values = c("Tidal" = 17, "Nontidal" = 16)) +
  scale_color_manual(name = "Location", values = Site_palette) +
  theme_classic() +
  labs( x = paste0("PCoA Axis 1 (",round(variance_family[1], 1),"%)"),
    y = paste0("PCoA Axis 2 (",round(variance_family[2], 1),"%)")) +
  theme(
    legend.text = element_text(size = 9),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 12),
    legend.position = "right")

# Display plot
pcoa_plot_family

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/PCoA_Bacteria_Family.png",
  plot = pcoa_plot_family, width = 8, height = 6, units = "in")

#PERMANOVA to test whether bacterial family composition differs between tidal and nontidal
adonis2(bray_dist_family ~ Site_type,data = pcoa_data_family,permutations = 999)
#R² = 0.49763 so tidal vs. nontidal classification explains approximately 49.8% of the variation in bacterial family composition among your samples
#p = 0.001 so bacterial family composition differs significantly between tidal and nontidal sampling sites


#NOW SEPARATE OUT TIDAL AND NONTIDAL SITES TO MAKE SEPARATE PCOA PLOTS OF THE BACTERIA FAMILIES IDENTIFIED
# create data set for tidal sites
pcoa_tidal <- pcoa_data_family %>%
  filter(Site_type == "Tidal")

# create data set for nontidal sites
pcoa_nontidal <- pcoa_data_family %>%
  filter(Site_type == "Nontidal")

#create bacteria pcoa plot of tidal sites
PCoA_Bacteria_Family_Tidal <- ggplot(pcoa_tidal, aes(x = PCoA1, y = PCoA2)) +
  stat_ellipse(aes(color = Location, fill = Location, group = Location),
    geom = "polygon", alpha = 0.15, linewidth = 1.2, level = 0.9) +
  geom_point(aes(color = Location), size = 8) +
  scale_color_manual(values = Site_palette) +
  scale_fill_manual(values = Site_palette) +
  theme_classic() +
  labs(
    title = "A. Tidal Sites",
    x = paste0("PCoA Axis 1 (", round(variance_family[1], 1), "%)"),
    y = paste0("PCoA Axis 2 (", round(variance_family[2], 1), "%)"),
    color = "Location",
    fill = "Location") + xlim(-1, 1) + ylim(-.6, .6) + 
  theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
        axis.title = element_text(size = 14), strip.text = element_text(size = 14),
        legend.position = "bottom")

PCoA_Bacteria_Family_Tidal

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/PCoA_Bacteria_Family_Tidal_Sites.png",
  plot = PCoA_Bacteria_Family_Tidal, width = 8, height = 6, units = "in")


#create bacteria pcoa plot of non tidal sites
PCoA_Bacteria_Family_Nontidal <- ggplot(pcoa_nontidal, aes(x = PCoA1, y = PCoA2)) +
  stat_ellipse(aes(color = Location, fill = Location, group = Location),
               geom = "polygon", alpha = 0.15, linewidth = 1.2, level = 0.9) +
  geom_point(aes(color = Location), size = 8) +
  scale_color_manual(values = Site_palette) +
  scale_fill_manual(values = Site_palette) +
  theme_classic() +
  labs(
    title = "B. Nontidal Sites",
    x = paste0("PCoA Axis 1 (", round(variance_family[1], 1), "%)"),
    y = paste0("PCoA Axis 2 (", round(variance_family[2], 1), "%)"),
    color = "Location",
    fill = "Location") + xlim(.3, .65) + ylim(-.9, .9) + 
  theme(axis.text.x = element_text(size = 12), axis.text.y = element_text(size = 12),
        axis.title = element_text(size = 14), strip.text = element_text(size = 14),
        legend.position = "bottom")

PCoA_Bacteria_Family_Nontidal

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/PCoA_Bacteria_Family_Nontidal_Sites.png",
  plot = PCoA_Bacteria_Family_Nontidal, width = 8, height = 6, units = "in")

#combine tidal and nontidal plot
combined_bacteria_family_site_pcoas <- PCoA_Bacteria_Family_Tidal + PCoA_Bacteria_Family_Nontidal +
  plot_layout(ncol = 2)

combined_bacteria_family_site_pcoas

#save combined plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/PCoA_Bacteria_Family_Tidal_Nontidal.png",
  plot = combined_bacteria_family_site_pcoas, width = 12, height = 6, units = "in")




#MONTH PLOTS

#pcoa of bacteria family, colored by MONTH, ellipses around months
pcoa_plot_family_month <- ggplot(pcoa_data_family,aes(x = PCoA1, y = PCoA2)) +
  stat_ellipse(aes(color = Month, fill = Month, group = Month), # Ellipses first  so they go behind points
    geom = "polygon", alpha = 0.15, linewidth = 1.5, level = 0.95) +
  scale_color_manual(values = Month_palette) +
  scale_fill_manual(values = Month_palette) +
  ggnewscale::new_scale_color() +
  geom_point(aes(color = Month, shape = Site_type),#add points now so they're in front
    size = 8) +
  scale_shape_manual(name = "Site Type", values = c("Tidal" = 17,"Nontidal" = 16)) +
  scale_color_manual(name = "Month", values = Month_palette) +
  theme_classic() +labs(x = paste0("PCoA Axis 1 (",round(variance_family[1], 1),"%)"),
                        y = paste0("PCoA Axis 2 (", round(variance_family[2], 1), "%)")) +
  theme(
    legend.text = element_text(size = 9),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 12),
    legend.position = "right")

# Display plot
pcoa_plot_family_month

ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/PCoA_Bacteria_Family_Month.png",
  plot = pcoa_plot_family_month, width = 12,height = 10, units = "in")

#PERMANOVA to test whether bacterial family composition differs by month
adonis2(bray_dist_family ~ Month,data = pcoa_data_family,permutations = 999)
#R² = 0.11347 so Sampling month explains approximately 11.3% of the variation in bacterial family composition.
#p = 0.009
#p-value < 0.05, so bacterial family composition differs among at least some of the sampling months.

#Run pairwise PERMANOVA for each month to determine which month is different
# Get all pairwise month combinations
month_comparisons <- combn(
  unique(pcoa_data_family$Month), 2,simplify = FALSE)

# Run pairwise PERMANOVA
pairwise_month_family <- map_dfr(month_comparisons,function(months) {
    # Identify samples belonging to the two months
    keep <- pcoa_data_family$Month %in% months
    # Subset Bray-Curtis distance matrix
    dist_subset <- as.dist(
      as.matrix(bray_dist_family)[keep, keep])
    # Subset metadata
    metadata_subset <- pcoa_data_family[keep, ]
    # Run PERMANOVA
    result <- adonis2(
      dist_subset ~ Month,
      data = metadata_subset,
      permutations = 999)
    # Return results
    tibble(
      Month1 = as.character(months[1]),
      Month2 = as.character(months[2]),
      R2 = result$R2[1],
      F_value = result$F[1],
      p_value = result$`Pr(>F)`[1])})

# Adjust p-values
pairwise_month_family <- pairwise_month_family %>%
  mutate(
    p_adjusted = p.adjust(p_value, method = "BH"))

# View results
pairwise_month_family
#September and December are significantly different (p = 0.036)


#MAKE SEPARATE PCOAS BY MONTH FOR TIDAL AND NONTIDAL SITES
#create bacteria pcoa plot of tidal sites
PCoA_Bacteria_Family_Tidal_Month <- ggplot(pcoa_tidal, aes(x = PCoA1, y = PCoA2)) +
  geom_point(aes(color = Month), size = 8) +
  stat_ellipse(aes(color = Month, fill = Month, group = Month),
               geom = "polygon", alpha = 0.15, linewidth = 1.2, level = 0.9) +
  scale_color_manual(values = Month_palette) +
  scale_fill_manual(values = Month_palette) +
  theme_classic() +
  labs(
    title = "A. Tidal Sites",
    x = paste0("PCoA Axis 1 (", round(variance_family[1], 1), "%)"),
    y = paste0("PCoA Axis 2 (", round(variance_family[2], 1), "%)"),
    color = "Month",
    fill = "Month") + xlim(-1.2, 1) + ylim(-1, 1) +
  theme(legend.text = element_text(size = 9),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        axis.text.x = element_text(size = 11),
        axis.text.y = element_text(size = 12),
        legend.position = "right")

PCoA_Bacteria_Family_Tidal_Month

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/PCoA_Bacteria_Family_Tidal_Month.png",
  plot = PCoA_Bacteria_Family_Tidal_Month, width = 8, height = 6, units = "in")


#create bacteria pcoa plot of nontidal sites
PCoA_Bacteria_Family_nontidal_Month <- ggplot(pcoa_nontidal, aes(x = PCoA1, y = PCoA2)) +
  geom_point(aes(color = Month), size = 8) +
  stat_ellipse(aes(color = Month, fill = Month, group = Month),
               geom = "polygon", alpha = 0.15, linewidth = 1.2, level = 0.9) +
  scale_color_manual(values = Month_palette) +
  scale_fill_manual(values = Month_palette) +
  theme_classic() +
  labs(
    title = "B. Nontidal Sites",
    x = paste0("PCoA Axis 1 (", round(variance_family[1], 1), "%)"),
    y = paste0("PCoA Axis 2 (", round(variance_family[2], 1), "%)"),
    color = "Month",
    fill = "Month") + xlim(-1.2, 1) + ylim(-1, 1) +
  theme(legend.text = element_text(size = 9),
        axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        axis.text.x = element_text(size = 11),
        axis.text.y = element_text(size = 12),
        legend.position = "right")

PCoA_Bacteria_Family_nontidal_Month

#save plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/PCoA_Bacteria_Family_Nontidal_Month.png",
  plot = PCoA_Bacteria_Family_nontidal_Month, width = 8, height = 6, units = "in")

#combine tidal and nontidal plot
combined_bacteria_family_month_pcoas <- PCoA_Bacteria_Family_Tidal_Month + PCoA_Bacteria_Family_nontidal_Month +
  plot_layout(ncol = 2)

combined_bacteria_family_month_pcoas

#save combined plot
ggsave(
  "C:/Users/ndane/OneDrive - USNH/Documents/R/Harvey_Lab/ARGprofiler/figures/PCoA_Bacteria_Family_Month_Tidal_Nontidal.png",
  plot = combined_bacteria_family_month_pcoas, width = 12, height = 6, units = "in")



