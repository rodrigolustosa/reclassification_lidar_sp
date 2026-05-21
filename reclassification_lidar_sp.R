# ---------------------------------------------------------------------------- #
# Name         : Reclassification of LiDAR data from Sao Paulo
# Description  : Empiricaly reclassify LiDAR data from 2020 of the Municipality
#                of Sao Paulo (Nuvem de pontos MDS 2020)
# Developed by : Rodrigo Lustosa
# Writing date : 21 May 2026 16:50 (GMT CEST)
# ---------------------------------------------------------------------------- #

# initialization ----------------------------------------------------------

# packages
library(lidR)
library(tidyverse)
library(terra)
library(data.table)

# directory and file names
proj_name  <- "vila_mariana"
dir_data   <- "dados/geosampa/2020"
dir_mds    <- "MDS"
# dir_mdt    <- "MDT"
dir_output <- "products"
# file_name <- "3316-222/MDS_3316-222_1000.laz" # sul oeste
# file_name <- "3316-231/MDS_3316-231_1000.laz" # sul leste
# file_name <- "3314-454/MDS_3314-454_1000.laz" # norte oeste
# file_name <- "3314-463/MDS_3314-463_1000.laz" # norte leste


# ---------------------------------------------------------------------------- #