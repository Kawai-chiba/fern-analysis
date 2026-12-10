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
    elevation, year, institutionCode, catalogNumber
  )

#Save raw data
write_csv(ferns_raw, "data_raw/hymenophyllaceae_gbif.csv")

#Load raw data from file
ferns_raw <- read.csv("data_raw/hymenophyllaceae_gbif.csv")

select(ferns_raw, species, lat = decimalLatitude, long = decimalLongitude)

ferns_raw |> select(species, lat = decimalLatitude, long = decimalLongitude)

# use filter() to choose rows based on condition
ferns_raw |> filter(year >= 2020)

# use mutate() to change the contents of a column
ferns_raw |> 
  filter(!is.na(coordinateUncertaintyInMeters)) |>
  mutate(uncertainly_km = coordinateUncertaintyInMeters / 1000) |>
  select(coordinateUncertaintyInMeters, uncertainly_km)

ferns_raw |> count(taxonRank, sort = TRUE)  

ferns_raw |>
  distinct(species) |>
  nrow()

ferns_raw |> count(species, sort = TRUE)

# Top 10 species by number of records
ferns_raw |>
  filter(!is.na(species)) |>
  count(species, sort = TRUE, name = "n_records") |>
  slice_head(n = 10) |>
  ggplot(aes(x = n_records, y = reorder(species, n_records))) +
  geom_col() +
  labs(x = "記録数", y = NULL) +
  theme_bw()

ggsave("results/top10_species.png", width = 6, height = 4)


ferns <- ferns_raw |>
  filter(!is.na(species)) |>                          # 種名がある
  mutate(coordinateUncertaintyInMeters =
           replace_na(coordinateUncertaintyInMeters, 0)) |> # 誤差 NA → 0
  filter(coordinateUncertaintyInMeters <= 10000) |>    # 座標の誤差 10km 以下
  select(species, lat = decimalLatitude, long = decimalLongitude) |>
  distinct()                                           # 重複を除く

# Create presence-absence matrix
grid_size <- 0.2

ferns_grid <- ferns |>
  mutate(
    lat_cell  = floor(lat / grid_size) * grid_size + grid_size / 2,
    long_cell = floor(long / grid_size) * grid_size + grid_size / 2
  ) |>
  distinct(species, lat_cell, long_cell) |>
  mutate(present = 1)                      # この地点にいる = 1

ferns_grid

comm_matrix <- ferns_grid |>
  pivot_wider(names_from = species, values_from = present, values_fill = 0)

dim(comm_matrix)

richness <- ferns_grid |>
  count(lat_cell, long_cell, name = "richness")


library(sf)
japan <- rnaturalearth::ne_countries(
  country = "Japan", scale = "medium", returnclass = "sf"
)

richness_map <- ggplot() +
  geom_sf(data = japan, fill = "grey90", color = "grey60") +
  geom_tile(
    data = richness,
    aes(x = long_cell, y = lat_cell, fill = richness)
  ) +
  scale_fill_distiller(palette = "YlOrRd", direction = 1) +
  labs(
    title = "コケシノブ科の種数分布（0.2°グリッド）",
    x = NULL, y = NULL, fill = "種数"
  ) +
  theme_bw()

# Save map
ggsave("results/richness_map.png", richness_map, width = 6, height = 6)

# Mean richness by latitude cell (occupied cells only)
richness |>
  summarise(mean_richness = mean(richness), .by = lat_cell) |>
  ggplot(aes(x = lat_cell, y = mean_richness)) +
  geom_line() +
  geom_point() +
  labs(x = "緯度", y = "平均種数") +
  theme_bw()

ggsave("results/richness_by_lat.png", width = 6, height = 6)
