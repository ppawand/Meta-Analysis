# Load libraries
library(readxl)
library(ggplot2)
library(sf)
library(dplyr)
library(rnaturalearth)
library(rnaturalearthdata)

# data
sites <- read_excel("~/Desktop/Meta_analysis_final/MetaData.xlsx", sheet = 4)
sites <- sites %>% 
  dplyr::select(site.id, lat, lon, mat, map)


# Remove duplicate coordinates
sites <- sites %>%
  distinct(lat, lon, .keep_all = TRUE)

# Convert to sf object

sites_sf <- st_as_sf(sites, coords = c("lon", "lat"), crs = 4326)


# Get world map

world <- ne_countries(scale = "medium", returnclass = "sf")


# Plot

p <- ggplot() +
  geom_sf(data = world, fill = "gray95", color = "gray70", linewidth = 0.3) +
  geom_sf(data = sites_sf,
          aes(fill = map),
          shape = 21,
          size = 3,
          color = "black",
          alpha = 0.9,
          stroke = 0.3) +
  scale_fill_gradientn(
    colors = c("#8c510a", "#d8b365", "#f5f5f5", "#5ab4ac", "#01665e"),
    name = "MAP (mm)"
  ) +
  coord_sf(expand = FALSE) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "right"
  )

p
