# Set up folders
dir.create("data_raw", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# Load packages
library(tidyverse)
library(rgbif)
library(ftolr)
library(ape)

#GBIF records search
ferns_gbif <- occ_search(
  scientificName = "Blechnaceae",         # シシガシラ科
  country        = "NZ",                  # ニュージーランド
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
write_csv(ferns_raw, "data_raw/blechnaceae_nz_gbif.csv")

#Load raw data from file
ferns_raw <- read.csv("data_raw/blechnaceae_nz_gbif.csv")

select(ferns_raw, species, lat = decimalLatitude, long = decimalLongitude)

ferns_raw |> select(species, lat = decimalLatitude, long = decimalLongitude)

# use filter() to choose rows based on condition
ferns_raw |> filter(year >= 2020)

# use mutate() to change the contents of a column
ferns_raw |> 
  filter(!is.na(coordinateUncertaintyInMeters)) |>
  mutate(uncertainty_km = coordinateUncertaintyInMeters / 1000) |>
  select(coordinateUncertaintyInMeters, uncertainty_km)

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

ggsave("results/top10_species_nz.png", width = 6, height = 4)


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
nz <- rnaturalearth::ne_countries(       
  country = "New Zealand",                
  scale = "medium", returnclass = "sf"
)

richness_map <- ggplot() +
  geom_sf(data = nz, fill = "grey90", color = "grey60") +
  geom_tile(
    data = richness,
    aes(x = long_cell, y = lat_cell, fill = richness)
  ) +
  scale_fill_distiller(palette = "YlOrRd", direction = 1) +
  coord_sf(xlim = c(166, 179), ylim = c(-48, -34)) +
  labs(
    title ="シシガシラ科の種数分布（ニュージーランド・0.2°グリッド）",
    x = NULL, y = NULL, fill = "種数"
  ) +
  theme_bw()

# Save map
ggsave("results/richness_map_nz.png", richness_map, width = 6, height = 6)

# Mean richness by latitude cell (occupied cells only)
richness |>
  summarise(mean_richness = mean(richness), .by = lat_cell) |>
  ggplot(aes(x = lat_cell, y = mean_richness)) +
  geom_line() +
  geom_point() +
  labs(x = "緯度", y = "平均種数") +
  theme_bw()

ggsave("results/richness_by_lat_nz.png", width = 6, height = 6)


# Phylogenetic diversity analysis
fern_tree <- ft_tree(drop_og = TRUE)

# Trim tree to Blechnaceae
ferns_grid <- ferns_grid |>
  mutate(species_tree = str_replace(species, " ", "_"))

species_list <- ferns_grid |>
  distinct(species_tree) |>
  mutate(in_tree = species_tree %in% fern_tree$tip.label)

species_list |>
  count(in_tree)

blechno_tree <- keep.tip(
  fern_tree,
  species_list |>
    filter(in_tree) |>
    pull(species_tree)
)
plot(blechno_tree, cex = 0.8)

# make function to calculate PD
calc_pd <- function(species, tree) {
  sub_tree <- keep.tip(tree, species)   # 群集の種だけの系統樹
  sum(sub_tree$edge.length)             # 枝の長さの合計
}

# try out our function
test_sp <- head(blechno_tree$tip.label, 2) 
calc_pd(test_sp, blechno_tree)

# calculate PD by grid cell
pd_by_cell <- ferns_grid |>
  filter(species_tree %in% blechno_tree$tip.label) |>
  group_by(lat_cell, long_cell) |>
  filter(n() >= 2) |>                     # 2種以上の地点
  summarize(
    richness = n(),
    pd       = calc_pd(species_tree, blechno_tree),  
    .groups  = "drop"
  )


# Richness vs phylogenetic diversity per grid cell
ggplot(pd_by_cell, aes(x = richness, y = pd)) +
  geom_point(alpha = 0.5) +
  labs(x = "種数", y = "系統多様性（PD）") +
  theme_bw()

pd_scatter <- ggplot(pd_by_cell, aes(x = richness, y = pd)) +
  geom_point(alpha = 0.5) +
  labs( 
   title = "ニュージーランド産シシガシラ科の種数と系統的多様性（PD）",
   x = "種数", y = "系統的多様性（PD）") +
  theme_bw()

ggsave("results/pd_vs_richness_nz.png", pd_scatter, width = 6, height = 5)

# Phylogenetic diversity (PD) map
pd_map <- ggplot() +
  geom_sf(data = nz, fill = "grey90", color = "grey60") +
  geom_tile(
    data = pd_by_cell,
    aes(x = long_cell, y = lat_cell, fill = pd)
  ) +
  scale_fill_distiller(palette = "YlGnBu", direction = 1) +
  coord_sf(xlim = c(166, 179), ylim = c(-48, -34)) +
  labs(
    title = "シシガシラ科の系統的多様性（PD）分布（ニュージーランド）",
    x = NULL, y = NULL, fill = "PD"
  ) +
  theme_bw()

ggsave("results/pd_map_nz.png", pd_map, width = 6, height = 6)
