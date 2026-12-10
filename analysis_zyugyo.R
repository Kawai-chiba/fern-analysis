# Set up folders
dir.create("data_raw", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# Load packages
library(tidyverse)
library(rgbif)

#GBIF records search
ferns_gbif <- occ_search(
  scientificName = "Hymenophyllaceae",   # コケシノブ科
  country        = "JP",                  # 日本
  hasCoordinate  = TRUE,                  # 緯度経度がある
  basisOfRecord  = "PRESERVED_SPECIMEN",  # 標本
  year           = "1980,2026",           # 1980年以降
  limit          = 10000
)

#Check the raw data results
ferns_gbif$meta$count

ferns_raw <- ferns_gbif$data


#Select only needed columns
ferns_raw <- ferns_raw |>
  select(
    key, species, scientificName, taxonRank,
    decimalLatitude, decimalLongitude, coordinateUncertaintyInMeters,
    year, institutionCode, catalogNumber
  )

#Save raw data
write_csv(ferns_raw, "data_raw/hymenophyllaceae_gbif.csv")
