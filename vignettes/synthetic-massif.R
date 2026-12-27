library(fastesm)
library(terra)
library(sf)

set.seed(2026)
H <- 40L
W <- 40L
dem <- rast(
  nrows = H, ncols = W,
  xmin = 0, xmax = 32000, ymin = 0, ymax = 32000,
  crs = "EPSG:3035"
)
xy <- as.data.frame(xyFromCell(dem, seq_len(H * W)))
names(xy) <- c("x", "y")

# Crisp three-peak equal-area mountain massif surrounded by coastal sea (NA)
p1 <- 2250 * exp(-((xy$x -  9500)^2 + (xy$y - 22500)^2) / (2 * 4500^2))
p2 <- 1950 * exp(-((xy$x - 23000)^2 + (xy$y - 19000)^2) / (2 * 4400^2))
p3 <- 1650 * exp(-((xy$x - 16000)^2 + (xy$y -  9000)^2) / (2 * 4400^2))
dome <- 560 * exp(-((xy$x - 16000)^2 + (xy$y - 16000)^2) / (2 * 11500^2))
ridge <- 75 * sin(xy$x / 2500 + 0.3) * cos(xy$y / 2400 - 0.2) *
  exp(-((xy$x - 16000)^2 + (xy$y - 16000)^2) / (2 * 12500^2))
elev_raw <- pmax(p1, p2, p3) + dome + ridge - 210
values(dem) <- ifelse(elev_raw >= 0, elev_raw, NA_real_)
names(dem) <- "elevation"

dem_df     <- as.data.frame(dem, xy = TRUE, na.rm = TRUE)
land_cells <- which(!is.na(values(dem, mat = FALSE)))
r_land     <- rast(dem)
values(r_land) <- ifelse(!is.na(values(dem, mat = FALSE)), 1L, NA_integer_)
land_poly  <- st_as_sf(as.polygons(r_land, dissolve = TRUE))

# Original ESM-verse publication palettes (zero external package dependencies)
PAL_SPECTRAL_REV <- grDevices::colorRampPalette(
  c("#434A8C", "#327DA8", "#5BB0A4", "#9ED1A8", "#D7E8B4", "#F6F2D9",
    "#F4CC78", "#F09B54", "#E36443", "#C23348", "#8C1438"),
  space = "Lab"
)(256L)

PAL_DIV_CHANGE <- grDevices::colorRampPalette(
  c("#8E1B24", "#C85A32", "#E28D64", "#F6D5C0", "#FAF8F5",
    "#E2EEF5", "#8AB8D0", "#3B7EA1", "#1B4F72"),
  space = "Lab"
)(256L)

# Static terrain + deterministic spatial noise so scenarios share micro-variation
n_tot <- H * W
eps_t  <- rnorm(n_tot, 0, 0.22)
eps_p  <- rnorm(n_tot, 0, 26)
eps_tc <- rnorm(n_tot, 0, 0.16)
eps_sm <- rnorm(n_tot, 0, 0.025)

slope_r <- terrain(dem, v = "slope", unit = "degrees")
slope_r[is.na(slope_r) & !is.na(dem)] <- 0

make_env_stack <- function(temp_shift = 0, precip_mult = 1.0, moist_shift = 0) {
  ev <- values(dem, mat = FALSE)
  ok <- !is.na(ev)
  t_v <- rep(NA_real_, n_tot)
  p_v <- rep(NA_real_, n_tot)
  tc_v <- rep(NA_real_, n_tot)
  sm_v <- rep(NA_real_, n_tot)

  t_v[ok]  <- 18.5 - 0.0062 * ev[ok] + 0.00008 * (16000 - xy$y[ok]) + eps_t[ok] + temp_shift
  p_v[ok]  <- (750 + 0.030 * (16000 - xy$x[ok]) + 0.09 * ev[ok] + eps_p[ok]) * precip_mult
  tc_v[ok] <- 0.96 * t_v[ok] + eps_tc[ok]
  sm_v[ok] <- pmin(1, pmax(0.05,
    0.52 + 0.20 * sin(pi * (xy$y[ok] - 4000) / 24000) -
      0.12 * cos(pi * xy$x[ok] / 18000) + eps_sm[ok] + moist_shift
  ))

  stk <- c(
    setValues(rast(dem), t_v),
    setValues(rast(dem), p_v),
    setValues(rast(dem), tc_v),
    slope_r,
    setValues(rast(dem), sm_v)
  )
  names(stk) <- c("temp", "precip", "temp_collinear", "slope", "soil_moist")
  stk
}

env_cur <- make_env_stack(0.0, 1.00,  0.00)
env_mid <- make_env_stack(1.3, 0.93, -0.07)
env_fut <- make_env_stack(2.5, 0.85, -0.14)
env_ext <- make_env_stack(3.7, 0.76, -0.21)

# Simulate 62 occurrences with realistic valley/ridge sampling clusters so thinning
# diagnostics span an informative spatial-autocorrelation decay curve
land_df <- as.data.frame(values(env_cur, mat = TRUE)[land_cells, , drop = FALSE])
suit_true <- exp(
  -0.5 * ((land_df$temp - 11.2) / 2.2)^2 -
   0.5 * ((land_df$precip - 930) / 210)^2 +
   0.35 * (land_df$soil_moist - 0.50)
)
pick_main <- sample(land_cells, size = 34L, replace = FALSE, prob = suit_true)
# Add local sampling clusters around 10 core sites + 4 exact near-duplicates
hub_cells <- sample(pick_main, size = 10L, replace = FALSE)
hub_xy    <- xyFromCell(dem, hub_cells)
clust_xy  <- do.call(rbind, lapply(seq_len(nrow(hub_xy)), function(i) {
  cbind(hub_xy[i, 1L] + rnorm(2L, 0, 1150),
        hub_xy[i, 2L] + rnorm(2L, 0, 1150))
}))
# Keep only clustered points that fall on land
clust_cells <- cellFromXY(dem, clust_xy)
clust_ok <- !is.na(clust_cells) & (clust_cells %in% land_cells)
clust_xy <- clust_xy[clust_ok, , drop = FALSE]
dup_xy <- xyFromCell(dem, sample(pick_main, size = 6L, replace = TRUE)) +
  cbind(rnorm(6L, 0, 160), rnorm(6L, 0, 160))

all_xy <- rbind(xyFromCell(dem, pick_main), clust_xy, dup_xy)
occ_raw <- data.frame(
  species = "Endemic_sp1",
  x       = all_xy[, 1L],
  y       = all_xy[, 2L],
  stringsAsFactors = FALSE
)

cleaned <- esm_clean_occurrences(occ_raw, env_cur, lon = "x", lat = "y", species = "species",
  dedup = "cell", min_occ = 5L, seed = 1L)
M <- esm_accessible_area(cleaned$data[, c("x", "y")], env_cur,
  method = "convex_hull_buffer", buffer_m = 4500, study_mask = land_poly)
ds <- esm_sample_pseudoabs(cleaned, env_cur, accessible_area = M, method = "geo_buffer",
  min_dist_m = 1000, n_pa = 55L, n_replicates = 1L, seed = 2L, n_threads = 1L)
vars <- c("temp", "precip")
folds <- esm_make_folds(ds, method = "stratified_kfold", k = 3L, seed = 4L, n_threads = 1L)
scenarios <- list(Baseline = env_cur, MidCentury = env_mid, Future = env_fut)
