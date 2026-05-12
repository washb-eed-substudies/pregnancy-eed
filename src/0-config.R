
#-------------------------------------
# EE substudies analysis 

# configure data directories
# source base functions
# load libraries
#-------------------------------------

library(tidyverse)
library(haven)
library(washb)
library(foreign)
library(data.table)
library(devtools)
library(kableExtra)
library(here)
library(mgcv)
library(psych)
library(VIM)


if(!require(faraway)){
  install.packages("faraway")
  library(faraway)
}

if(!require(washbgam)){
  devtools::install_github("washb-eed-substudies/washbgam")
  library(washbgam)
}

dropboxDir <- NULL
if(dir.exists("C:/Users/andre/Dropbox/WASHB-EE-analysis/WBB-EE-analysis/")){ 
  dropboxDir <- "C:/Users/andre/Dropbox/WASHB-EE-analysis/WBB-EE-analysis/"
}
if(dir.exists("/Users/audrielin/Dropbox/WBB-EE-analysis/")){ 
  dropboxDir <- "/Users/audrielin/Dropbox/WBB-EE-analysis/"
}
if(dir.exists("/Users/sophiatan/Dropbox/WASH/")){ 
  dropboxDir <- "/Users/sophiatan/Dropbox/WASH/"
}
if(dir.exists("/Users/lisa/Dropbox/WASH/")){ 
  dropboxDir <- "/Users/lisa/Dropbox/WASH/"
}

library(boxr)
#box_auth()
#d <- box_read(871638120165) %>% filter(pregnancy_immune == 1)

#-------------------------------------------------------------------------------
# Dataset path resolution
#
# Canonical dataset used for the published pregnancy-EED tables:
#   bangladesh-cleaned-master-data_corrected_sampledates.RDS
#
# Resolution order:
#   1. Environment variable PREGEED_DATA_PATH (highest priority)
#   2. First matching path in eed_data_candidates below
#
# To swap datasets without editing scripts, set:
#   Sys.setenv(PREGEED_DATA_PATH = "/path/to/file.RDS|.csv")
#-------------------------------------------------------------------------------
eed_data_candidates <- c(
  "C:/Users/andre/OneDrive/Documents/washb_substudies/eed-substudy-data/bangladesh-cleaned-master-data_corrected_sampledates.RDS",
  "/Users/audrielin/Dropbox/WBB-EE-analysis/bangladesh-cleaned-master-data_corrected_sampledates.RDS",
  "/Users/sophiatan/Dropbox/WASH/bangladesh-cleaned-master-data_corrected_sampledates.RDS",
  "/Users/lisa/Dropbox/WASH/bangladesh-cleaned-master-data_corrected_sampledates.RDS"
)

resolve_eed_data_path <- function(candidates = eed_data_candidates) {
  env_path <- Sys.getenv("PREGEED_DATA_PATH", unset = "")
  if (nzchar(env_path)) {
    if (!file.exists(env_path)) {
      stop("PREGEED_DATA_PATH set but file does not exist: ", env_path)
    }
    return(env_path)
  }
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0) {
    stop("No EED dataset found. Set PREGEED_DATA_PATH or add a path to ",
         "eed_data_candidates in src/0-config.R.")
  }
  hit[1]
}

load_eed_data <- function(path = resolve_eed_data_path()) {
  message("Loading EED data from: ", path)
  ext <- tolower(tools::file_ext(path))
  if (ext == "rds") {
    readRDS(path)
  } else if (ext == "csv") {
    read.csv(path, stringsAsFactors = FALSE)
  } else {
    stop("Unsupported data file extension: ", ext)
  }
}

theme_ki<-function(){
  theme_bw() %+replace%
    theme(
      strip.background = element_blank(),
      legend.position="none",
      plot.title = element_text(size = 16, face = "bold"),
      strip.text = element_text(size=14),
      axis.title = element_text(size=12),
      axis.text.y = element_text(size=10),
      axis.text.x = element_text(size=10, angle = 0, hjust = 0.5, vjust=.1)
    )
}

theme_set(theme_ki())

tableau10 <- c("#1F77B4","#FF7F0E","#2CA02C","#D62728",
               "#9467BD","#8C564B","#E377C2","#7F7F7F",
               "#BCBD22","#17BECF")


#save R package versions

# # Only run thise lines once when project is initialized 
# #Call renv::init() to initialize a new project-local environment with a private R library,
# renv::init(project=here()) 
# 
# # Only run thise line when packages are updated
# #Call renv::snapshot() to save the state of the project library to the lockfile (called renv.lock),
# renv::snapshot()
# 
# # Only run these lines when needed (upon initialization and then when package versions need to be restored)
# #call renv::restore() to  revert to the previous state as encoded in the lockfile 
# renv::restore()
