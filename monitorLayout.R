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
library(jsonlite)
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
  area_95_m2 = hr95@polygons[[1]]@area
)

hr_areas <- hr_areas |>
  mutate(area_95_ha = area_95_m2/10000)
getwd()
hr95_sf <- st_as_sf(hr95)
st_write(hr95_sf, "LagoDHR", driver = "ESRI Shapefile")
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


shp <- st_read("C:/Users/Jawor/Desktop/R_repos/woollySpatial/LagoDHR/LagoDHR.shp")

# Check projection — should be UTM (EPSG:32717 or similar)
st_crs(shp)
# reproject to standard UTM (in meters)
shp <- st_transform(shp, 4326)  # or whichever UTM zone you're in
st_write(shp_fixed, "C:/Users/Jawor/Desktop/R_repos/woollySpatial/LagoDHR/LagoDHR_UTM.shp", delete_dsn = TRUE)

# === 2. Shift coordinates so the minimum X and Y start near 0 ===
bbox <- st_bbox(shp)
shp_centered <- st_transform(shp, st_crs(shp))  # keep projection
shp_centered <- st_geometry(shp_centered) - c(bbox["xmin"], bbox["ymin"])

# === 3. Scale down coordinates to fit NetLogo’s limits ===
# NetLogo worlds typically handle coordinates between roughly -1000 and 1000 smoothly.
# Compute scaling factor based on the largest dimension:
x_range <- bbox["xmax"] - bbox["xmin"]
y_range <- bbox["ymax"] - bbox["ymin"]
scale_factor <- max(x_range, y_range) / 1000  # scale to ~1000 units wide

shp_scaled <- (shp_centered / scale_factor) |> st_as_sf()

# === 4. Save the scaled shapefile ===
output_path <- "C:/Users/Jawor/Desktop/R_repos/woollySpatial/LagoDHR/LagoDHR_scaled.shp"
st_write(shp_scaled, output_path, delete_dsn = TRUE)

# === 5. Check the result ===
plot(shp_scaled, col = "lightblue", main = "Scaled Lago DHR (for NetLogo)")

st_crs(shp)
st_bbox(shp)

# -------- USER: edit these paths & settings --------
in_shp  <- "C:/Users/Jawor/Desktop/R_repos/woollySpatial/LagoDHR/LagoDHR.shp"
out_shp <- "C:/Users/Jawor/Desktop/R_repos/woollySpatial/LagoDHR/LagoDHR_scaled_for_NetLogo.shp"
meta_json <- "C:/Users/Jawor/Desktop/R_repos/woollySpatial/LagoDHR/LagoDHR_scaled_metadata.json"

# Desired linear size in NetLogo units (max of width or height after scaling).
# NetLogo handles on the order of a few hundreds to a few thousands comfortably.
desired_size <- 1000
# --------------------------------------------------

# 1. read original shapefile
shp <- st_read(in_shp, quiet = FALSE)

# check CRS / bbox
print(st_crs(shp))
print(st_bbox(shp))

# 2. get original bbox and compute scale
bbox <- st_bbox(shp)
orig_xmin <- bbox["xmin"]
orig_ymin <- bbox["ymin"]
orig_xmax <- bbox["xmax"]
orig_ymax <- bbox["ymax"]

orig_width  <- as.numeric(orig_xmax - orig_xmin)
orig_height <- as.numeric(orig_ymax - orig_ymin)
max_dim <- max(orig_width, orig_height)

# compute scale_factor so largest dimension -> desired_size
scale_factor <- max_dim / desired_size

message("Original width: ", orig_width, "  height: ", orig_height)
message("Computed scale_factor: ", scale_factor, " (divide meters by this to get NetLogo units)")

# 3. shift (origin to xmin,ymin) and scale
# transform geometry: (x - xmin)/scale_factor, (y - ymin)/scale_factor
transform_geom <- function(geom) {
  coords <- st_coordinates(geom)
  # For multipolygons, st_coordinates gives a matrix with L1,L2 etc; we need to rebuild appropriately.
  # Easiest approach: use st_geometry + st_shift + st_scale via affine matrix
}

# Simpler: use geometry operations directly with sf:
# shift: subtract vector (orig_xmin, orig_ymin); scale: divide by scale_factor
shp_geom <- st_geometry(shp)
# subtract xmin, ymin
shp_shifted <- shp_geom - c(orig_xmin, orig_ymin)
# divide coordinates by scale_factor
shp_scaled_geom <- (shp_shifted) / scale_factor

# create new sf object keeping attributes
shp_scaled <- st_set_geometry(shp, shp_scaled_geom)

# 4. assign a valid projected CRS so NetLogo accepts the shapefile
# We'll use EPSG:3857 (Web Mercator) as a PROJCS placeholder (NetLogo accepts PROJCS).
# Note: numeric coordinates are now unitless scaled values — the CRS is just to satisfy NetLogo.
st_crs(shp_scaled) <- 3857

# 5. write the scaled shapefile
st_write(shp_scaled, out_shp, delete_dsn = TRUE)

# 6. save metadata so NetLogo can restore distances: xmin,ymin and scale_factor
meta <- list(
  orig_xmin = orig_xmin,
  orig_ymin = orig_ymin,
  orig_xmax = orig_xmax,
  orig_ymax = orig_ymax,
  orig_width = orig_width,
  orig_height = orig_height,
  desired_size = desired_size,
  scale_factor = scale_factor,
  units = "originally meters; after scaling use NetLogo units = meters / scale_factor",
  note = "NetLogo units = original meters divided by scale_factor. To get NetLogo spacing for 250 m, use 250 / scale_factor."
)
write_json(meta, meta_json, pretty = TRUE, auto_unbox = TRUE)

message("Saved scaled shapefile: ", out_shp)
message("Saved metadata: ", meta_json)

library(sf)

shp <- st_read("C:/Users/Jawor/Desktop/R_repos/woollySpatial/LagoDHR/LagoDHR_scaled_for_NetLogo.shp")

# Reproject to UTM Zone 18S
shp_utm <- st_transform(shp, 32718)

# Save clean shapefile
st_write(shp_utm, "C:/Users/Jawor/Desktop/R_repos/woollySpatial/LagoDHR/LagoDHR_clean_UTM18S.shp", delete_dsn = TRUE)


library(sf)

# --- Load original shapefile ---
shp <- st_read("C:/Users/Jawor/Desktop/R_repos/woollySpatial/LagoDHR/LagoDHR_clean_UTM18S.shp")

# --- Compute original bounding box ---
bbox <- st_bbox(shp)
orig_min_x <- bbox["xmin"]
orig_min_y <- bbox["ymin"]
orig_max_x <- bbox["xmax"]
orig_max_y <- bbox["ymax"]

orig_width  <- orig_max_x - orig_min_x
orig_height <- orig_max_y - orig_min_y

# --- Desired NetLogo world size ---
desired_width  <- 200
desired_height <- 200

# --- Scale factor ---
scale_factor <- min(desired_width / orig_width,
                    desired_height / orig_height)

# --- Function to scale and close a single polygon ---
scale_polygon <- function(polygon) {
  scaled_rings <- lapply(polygon, function(ring) {
    coords <- ring[,1:2]
    # Shift lower-left corner to (0,0) and scale
    coords <- (coords - c(orig_min_x, orig_min_y)) * scale_factor
    # Ensure ring is closed
    if (!all(coords[1,] == coords[nrow(coords),])) {
      coords <- rbind(coords, coords[1,])
    }
    coords
  })
  st_polygon(scaled_rings)
}

# --- Transform all geometries ---
shp_scaled <- st_geometry(shp) |> 
  lapply(function(g) {
    # If MULTIPOLYGON, apply to each polygon
    if (inherits(g, "MULTIPOLYGON")) {
      st_multipolygon(lapply(g, scale_polygon))
    } else if (inherits(g, "POLYGON")) {
      scale_polygon(g)
    } else {
      stop("Unsupported geometry type")
    }
  }) |> st_sfc(crs = st_crs(shp))

# --- Assign back and save ---
shp$geometry <- shp_scaled
st_write(shp, "C:/Users/Jawor/Desktop/R_repos/woollySpatial/LagoDHR/LagoDHR_scaled_for_NetLogo.shp", delete_layer = TRUE)
