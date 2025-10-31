#KDE code
#Need to measure HR of group D, overlay a grid centered around HR
#with points every 100, 200, 250, 300, 350 meters apart

library(tidyverse)
library(sf)
library(adehabitatHR)
library(readr)
library(sp)
library(leaflet)
library(prettymapr)
library(ggplot2)
getwd()

avs <- read.csv("AVS.csv")
avs <- avs |>
  filter(Group == "Lagothrix D") |>
  mutate(Obs.Sample.ID = as.numeric(str_remove(Obs.Sample.ID, "OS"))) |>
  filter(Obs.Sample.ID >= 40601 & Obs.Sample.ID <= 40656) |>
  mutate(AVnum = as.numeric(str_remove(Avistaje.ID, "AV")))

data2025 <- read.csv("avgPoints.csv")
data2025 <- data2025 |>
  mutate(AVnum = as.numeric(str_remove(AV_ID, "AV"))) |>
  filter(AVnum %in% c(74123, 74124, 74125, 74137, 74148, 74165))

LagoD <- read.csv("LagoDCombined_data.csv")
LagoD2 <- LagoD |>
  mutate(AV_ID = Avistaje.ID, mean_xProj = mean_x_proj, mean_yProj = mean_y_proj, lat = mean_latitude, lon = mean_longitude) |>
  select(AV_ID, mean_xProj, mean_yProj, lon, lat)

data2025 <- data2025 |>
  select(AV_ID, mean_xProj, mean_yProj, lon, lat)

allLago <- bind_rows(LagoD2, data2025)

coords <- allLago[, c("mean_xProj", "mean_yProj")]
spdf <- SpatialPointsDataFrame(coords, data = allLago,
                               proj4string = CRS("+proj=utm +zone=18 +south +datum=WGS84 +units=m +no_defs"))

spdf$Group <- factor("Lagothrix_D")

kud <- kernelUD(spdf[, "Group"], h = "href", grid = 200)

hr95 <- getverticeshr(kud, percent = 95)

hr_areas <- data.frame(
  Group = "Lagothrix_D",
  area_95_m2 = hr95@polygons[[1]]@Polygons[[1]]@area
)

hr_areas <- hr_areas |>
  mutate(area_95_ha = area_95_m2/10000)

hr95_sf <- st_as_sf(hr95)
plot(hr95, col = adjustcolor("blue", alpha.f = 0.3))
hr95_sf <- st_transform(hr95_sf, 4326)

leaflet() |>
  addProviderTiles("OpenTopoMap") |>
  addPolygons(
    data = hr95_sf,
    color = "blue", weight = 2, fillOpacity = 0.3,
    label = "95% KDE"
  )

hr95_sf <- st_transform(hr95_sf, 32718)
#center of HR
center <- st_centroid(hr95_sf)
#Bounding box around HR
bbox <- st_bbox(hr95_sf)

#setting buffer around bbox to cover full range
bufferM <- 500
bbox_expaded <- bbox + c(-bufferM, -bufferM, bufferM, bufferM)

#create grid of 250m spaceing of points
grid_points <- st_make_grid(
  st_as_sfc(bbox_expaded),
  cellsize = 250,
  what = "centers"
)
#Convert points to sf object
grid_sf <- st_sf(geometry = grid_points)
#Keep grid points inside HR
grid_inside <- grid_sf[hr95_sf, ]

plot(st_geometry(hr95_sf), col = "lightblue", main = "Grid over 95% KDE")
plot(st_geometry(grid_sf), add = TRUE, pch = 19, col = "red")
plot(st_geometry(center), add = TRUE, pch = 8, col = "black", cex = 2)
# Add a scale bar (in meters since your CRS is projected)
addscalebar(plotepsg = 32718, pos = "bottomleft", distance = 250, units = "m")

# Ensure both are in the same CRS (use projected version)
grid_sf <- st_transform(grid_sf, st_crs(hr95_sf))

# Keep only points inside home range
grid_inside <- grid_sf[hr95_sf, ]

# Count them
n_points_inside <- nrow(grid_inside)

n_points_inside

leaflet() |>
  addProviderTiles("OpenTopoMap") |>
  addPolygons(
    data = hr95_sf |> st_transform(4326),  # make sure it's in lat/long
    color = "blue", weight = 2, fillOpacity = 0.3,
    label = "95% KDE"
  ) |>
  addCircleMarkers(
    data = grid_inside |> st_transform(4326),
    radius = 3, color = "red", label = "Grid point"
  ) |>
  addCircleMarkers(
    data = center |> st_transform(4326),
    radius = 6, color = "black", fillColor = "yellow", fillOpacity = 1,
    label = "Center"
  ) |>
  addScaleBar(
    position = "bottomleft",     # can be "bottomright", "topleft", or "topright"
    options = scaleBarOptions(
      maxWidth = 200,            # max width in pixels
      metric = TRUE,             # show meters/km
      imperial = FALSE,          # hide miles/feet
      updateWhenIdle = TRUE
    )
  )

#Triangle lattice setup
# Parameters
spacing <- 250    # spacing between neighboring points (m)

# 1) Ensure home range polygon in a projected CRS (meters).
#    Use UTM zone 18S (EPSG:32718) - replace if you need a different zone
if (!exists("hr95_m")) {
  hr95_m <- st_transform(hr95_sf, 32718)
} else {
  # ensure CRS is meters (EPSG:32718); if not, reproject
  if (st_crs(hr95_m)$epsg != 32718) hr95_m <- st_transform(hr95_m, 32718)
}

# 2) Get bbox and expand slightly so edges are covered
bbox <- st_bbox(hr95_m)
buffer_m <- spacing
bbox_expanded <- bbox + c(-buffer_m, -buffer_m, buffer_m, buffer_m)

# 3) Build x and y sequences for the triangular lattice
x_seq <- seq(from = bbox_expanded["xmin"], to = bbox_expanded["xmax"], by = spacing)
y_step <- spacing * sqrt(3) / 2    # vertical spacing for equilateral triangles
y_seq <- seq(from = bbox_expanded["ymin"], to = bbox_expanded["ymax"], by = y_step)

# 4) Create coordinates with proper offset per row
# We'll build with explicit row index so offsets are correct
coords_list <- vector("list", length(y_seq))
for (i in seq_along(y_seq)) {
  y_val <- y_seq[i]
  # offset alternate rows by spacing/2
  x_offset <- ifelse((i - 1) %% 2 == 0, 0, spacing / 2)
  xs <- x_seq + x_offset
  coords_list[[i]] <- cbind(x = xs, y = rep(y_val, length(xs)))
}
coords_mat <- do.call(rbind, coords_list)
tri_grid <- st_as_sf(as.data.frame(coords_mat), coords = c("x", "y"), crs = 32718)

# 5) (Optional) ensure the centroid is one of the grid points.
#    If you want the centroid to be a grid node exactly, you must align the sequences to the centroid.
#    The code above creates a lattice aligned to bbox; to force centroid in lattice, see comment below.

# 6) Keep only points inside the home range
tri_inside <- tri_grid[hr95_m, , drop = FALSE]

# 7) Quick checks / counts
total_points <- nrow(tri_grid)
inside_points <- nrow(tri_inside)
cat("Total lattice points created:", total_points, "\n")
cat("Points inside HR:", inside_points, "\n")

# 8) Convert to lat-long for Leaflet and plot
tri_inside_ll <- st_transform(tri_inside, 4326)
center_ll <- st_transform(st_centroid(hr95_m), 4326)
hr95_ll <- st_transform(hr95_m, 4326)

leaflet() |>
  addProviderTiles("OpenTopoMap") |>
  addPolygons(data = hr95_ll,
              color = "blue", weight = 2, fillOpacity = 0.25,
              label = "95% KDE") |>
  addCircleMarkers(data = tri_inside_ll,
                   radius = 3, color = "red", label = "Triangular grid point") |>
  addCircleMarkers(data = center_ll,
                   radius = 6, color = "black", fillColor = "yellow", fillOpacity = 1,
                   label = "Center") |>
  addScaleBar(position = "bottomleft",
              options = scaleBarOptions(metric = TRUE, imperial = FALSE))
