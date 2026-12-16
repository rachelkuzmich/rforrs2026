# Day 4: Nov 13

# Practice:
# Classify lidar and multispectral data
# Assess and compare classification performance
# Extract summary statistics
# Export maps and tabular outputs

# I suggest that you leave this code as is
# And open another file as a "sandbox" where you edit and test the code
# I want you to get messy in here :)

# Load libraries
library(terra)
library(lidR)
library(nnet)         # Statistical classifier (Multinomial Logistic Regression)
library(randomForest) # Machine Learning classifier (install.packages("randomForest") if needed)

# Get data and prep ####
crop_dir   <- file.path(".", "rsdata", "crop")
output_dir <- file.path(".", "rsdata", "day2_output")

# Lidar (consistent 2-digit year: _16 and _24)
las_16_raw <- lidR::readLAS(file.path(crop_dir, "CROP_NEON_HARV_lidar_2016.laz"))
las_24_raw <- lidR::readLAS(file.path(crop_dir, "CROP_NEON_HARV_lidar_2024.laz"))

# Hyper- and multi-spectral
hsi_16 <- terra::rast(file.path(output_dir, "PREPROCESSED_HARV_HYPERSPECTRAL_2016.tif"))
hsi_16 <- terra::flip(hsi_16, direction = "vertical") # Flip orientation
msi_16 <- terra::rast(file.path(output_dir, "HARMONIZED_HARV_MULTISPECTRAL_2016.tif"))

# 1m reference grid template
grid_template_1m <- hsi_16[[1]] * 0

align_to_template <- function(metric_raster, template) {
  resampled <- terra::resample(metric_raster, template, method = "bilinear")
  terra::ext(resampled) <- terra::ext(template)
  terra::crs(resampled) <- terra::crs(template)
  return(resampled)
}

# Extract RGB bands by wavelength (HS) and band name (MS)
hsi_nm <- as.numeric(gsub(".*_([0-9.]+)(nm)?$", "\\1", names(hsi_16)))
get_hsi_nm <- function(target_nm) {
  idx <- which.min(abs(hsi_nm - target_nm))
  cat(sprintf("   • HSI Target %5.1f nm -> %s\n", target_nm, names(hsi_16)[idx]))
  return(hsi_16[[idx]])
}

# Get MS RGB bands dynamically by name
msi_names_low <- tolower(names(msi_16))
msi_red_16    <- if (any(grepl("red",   msi_names_low))) msi_16[[grep("red",   msi_names_low)]] else msi_16[[1]]
msi_green_16  <- if (any(grepl("green", msi_names_low))) msi_16[[grep("green", msi_names_low)]] else msi_16[[2]]
msi_blue_16   <- if (any(grepl("blue",  msi_names_low))) msi_16[[grep("blue",  msi_names_low)]] else msi_16[[3]]

# Target HSI bands for RGB and vegetation indices
hsi_blue_16  <- get_hsi_nm(480)
hsi_green_16 <- get_hsi_nm(550)
hsi_red_16   <- get_hsi_nm(670)

# Stack bands for plotting, and do a quick plot check
hsi_rgb_16 <- c(hsi_red_16, hsi_green_16, hsi_blue_16)
msi_rgb_16 <- c(msi_red_16, msi_green_16, msi_blue_16)
names(hsi_rgb_16) <- names(msi_rgb_16) <- c("red", "green", "blue")

par(mfrow = c(1, 2), mar = c(2, 2, 3, 2))
terra::plotRGB(msi_rgb_16, r = 1, g = 2, b = 3, stretch = "lin", axes = FALSE,
               main = "Multispectral RGB Composite (2016)")
terra::plotRGB(hsi_rgb_16, r = 1, g = 2, b = 3, stretch = "lin", axes = FALSE,
               main = "Hyperspectral Target RGB Composite (2016)")
par(mfrow = c(1, 1))

# Now bring in the lidar
# Quick re-run of 2016 workflow
las_16_classified <- lidR::classify_ground(las_16_raw, algorithm = lidR::csf())
dtm_16_idw        <- lidR::grid_terrain(las_16_classified, res = 1, algorithm = lidR::knnidw(k = 10, p = 2))
las_16_normalized <- lidR::normalize_height(las_16_classified, dtm_16_idw)
las_16_tagged     <- lidR::classify_noise(las_16_normalized, lidR::ivf(res = 5, n = 3))
las_16_clean      <- lidR::filter_poi(las_16_tagged, Classification != LASNOISE, Z >= 0)
chm_16_spikefree  <- lidR::rasterize_canopy(las_16_clean, res = 0.5, algorithm = lidR::spikefree(1.5))

# Quick plot check
plot(dtm_16_idw, col = lidR::height.colors(50), main = "2016 DTM")
plot(chm_16_spikefree, col = lidR::height.colors(50), main = "2016 CHM")

#Check density
dens_16 <- lidR::rasterize_density(las_16_clean, res = 1)
plot(dens_16, main = "2016 Pulse Density (pts/m²)")

if ("Overlap_flag" %in% names(las_16_clean@data)) {
  las_16_clean <- lidR::filter_poi(las_16_clean, Overlap_flag == FALSE)
}
if ("ScanAngleRank" %in% names(las_16_clean@data)) {
  las_16_clean <- lidR::filter_poi(las_16_clean, abs(ScanAngleRank) <= 15)
}
las_16_bal <- lidR::decimate_points(las_16_clean, lidR::homogenize(density = 4, res = 2, use_pulse = TRUE))
# Warning message, so we are going to retrieve pulses to be safe
# Check if valid gpstime exists to reconstruct individual laser pulses
if ("gpstime" %in% names(las_16_clean@data) && length(unique(las_16_clean$gpstime)) > 1) {
  las_16_clean <- lidR::retrieve_pulses(las_16_clean)
  las_16_bal   <- lidR::decimate_points(las_16_clean, lidR::homogenize(density = 4, res = 2, use_pulse = TRUE))
} else {
  # Fallback if gpstime was stripped from the LAS file: decimate by points
  message("No valid gpstime found; falling back to point-based homogenization.")
  las_16_bal   <- lidR::decimate_points(las_16_clean, lidR::homogenize(density = 4, res = 2, use_pulse = FALSE))
}
# Before-after check
dens_16_raw <- lidR::rasterize_density(lidR::filter_first(las_16_clean), res = 1)
dens_16_bal <- lidR::rasterize_density(lidR::filter_first(las_16_bal),   res = 1)
plot(dens_16_raw[[1]], col = viridis::viridis(50), range = c(0, 15), axes = FALSE, main = "2016 Raw")
plot(dens_16_bal[[1]], col = viridis::viridis(50), range = c(0, 15), axes = FALSE, main = "2016 Balanced")

# Select, extract and derive variables ####
# Choose a classification target for our study site
# Examples:
#   - Live vs. Dead/Stressed trees (snags)
#   - Dominant vs. Suppressed canopy vs. Understory/Open ground
#   - Deciduous (broadleaf) vs. Coniferous (needleleaf) stands
#
# My Target: 
#
# Next think about what bands, indices or lidar metrics may be relevant
#
# Relevant candidate variables: 

# Maybe you decide that HS derived NDVI is important to identify your target
hsi_nir_16  <- get_hsi_nm(800)
hsi_red_16  <- get_hsi_nm(670)
hsi_ndvi_16 <- (hsi_nir_16 - hsi_red_16) / (hsi_nir_16 + hsi_red_16)
names(hsi_ndvi_16) <- "hsi_ndvi"
plot(hsi_ndvi_16)

# Clamp values to [-1, 1]
hsi_ndvi_16 <- terra::clamp(hsi_ndvi_16, lower = -1, upper = 1, values = TRUE)
plot(hsi_ndvi_16)

# Your turn! Add your spectral indices here.
# And when you are done, combine them all into one aligned stack:
# E.g., spectral_features_16 <- c(hsi_ndvi_16, vi2_16, vi3_16)

# Maybe you decide that you want to add individual spectral bands
# Pull specific HSI wavelengths using get_hsi_nm() and give them clean names
hsi_re_16   <- get_hsi_nm(710)   # Red-edge
hsi_swir_16 <- get_hsi_nm(1650)  # Shortwave infrared
names(hsi_re_16)   <- "hsi_710nm"
names(hsi_swir_16) <- "hsi_1650nm"

# Your turn! 
# Add your own HSI indices or bands above, then edit the line below to drop them here
hsi_metrics_1m <- c(hsi_ndvi_16, hsi_re_16, hsi_swir_16)

# Or maybe you want to include all MS bands (msi_16)
msi_aligned_16 <- align_to_template(msi_16, grid_template_1m)
names(msi_aligned_16) <- paste0("msi_", tolower(names(msi_aligned_16)))

# Your turn!
# Extract bands or derive any MSI indices (e.g., VARI, from yesterday) and drop them here
msi_metrics_1m <- c(msi_aligned_16)

# Extract lidar metrics
# You can do them one by one or write a function

# Here is an example of one metric (max and SD) at a time
m_int_16 <- align_to_template(lidR::pixel_metrics(las_16_clean, ~mean(Intensity), res = 1), grid_template_1m)
zsd_16  <- align_to_template(lidR::pixel_metrics(las_16_clean, ~sd(Z), res = 1), grid_template_1m)
zmax_16 <- align_to_template(lidR::rasterize_canopy(las_16_clean, res = 1, algorithm = lidR::p2r()), grid_template_1m)
names(zsd_16)  <- "zsd"
names(zmax_16) <- "zmax"

?pixel_metrics
# See also here https://r-lidar.github.io/lidRbook/metrics.html
# And here https://github.com/r-lidar/lidR/wiki/stdmetrics

# And here is a custom function calculating mean height and % returns above the mean
my_lidar_metrics <- function(z, i) {
  list(
    pzabovezmean = sum(z > mean(z)) / length(z) * 100,
    zmean        = mean(z)
    # you can add more here....
  )
}

lidar_raw_16     <- lidR::pixel_metrics(las_16_clean, func = ~my_lidar_metrics(Z, Intensity), res = 1)
lidar_metrics_16 <- align_to_template(lidar_raw_16, grid_template_1m)

# Your turn!
# Drop all your chosen lidar metrics below
lidar_metrics_1m <- c(zmax_16, zsd_16, lidar_metrics_16)
lidar_metrics_1m[is.na(lidar_metrics_1m)] <- 0 # Fill single-return NAs (e.g., sd of 1 point)

# Maybe you decide that you want to rescale?
# For instance, at 1m, a single tree crown spans ~20-50 pixels, and some 1m cells
# may have 0 or 1 lidar returns. Coarser grids can summarize whole crowns or stands.

test_resolutions <- c(1, 2, 5, 10)

# This is a check for one metric at a time (SD of Z from lidar there)
scale_rasters <- lapply(test_resolutions, function(r) {
  m <- lidR::pixel_metrics(las_16_clean, ~sd(Z), res = r)
  names(m) <- paste0("zsd_", r, "m")
  return(m)
})
par(mfrow = c(2, 2))
for (i in seq_along(scale_rasters)) {
  plot(scale_rasters[[i]], main = paste("Height SD at", test_resolutions[i], "m Grid"))
}
par(mfrow = c(1, 1))

# Check % of grid cells with missing/single-return NAs at each resolution
na_check <- sapply(scale_rasters, function(r) {
  vals <- terra::values(r)
  round(sum(is.na(vals)) / length(vals) * 100, 2)
})
names(na_check) <- paste0(test_resolutions, "m")

# Percent of cells with NA
print(na_check)

# You can also go back to yesterday's code for more checks to decide your scale

# Automate the rescaling for lidar, HSI, MSI
# Your turn! Set coarse_res to your chosen coarser grid size (e.g., 2, 5, 10)
coarse_res <- 5

# Build the 1m fused product (unname() keeps your exact layer names!)
stacks_1m <- list()
if (exists("hsi_metrics_1m"))   stacks_1m$hsi   <- hsi_metrics_1m
if (exists("msi_metrics_1m"))   stacks_1m$msi   <- msi_metrics_1m
if (exists("lidar_metrics_1m")) stacks_1m$lidar <- lidar_metrics_1m

fused_metrics_1m <- terra::rast(unname(stacks_1m))

# Aggregate each sensor stack to the coarser resolution
# Note this is set to 5m by default, based on my sample code
# If you chose a coarser resolution make sure to update
if (exists("hsi_metrics_1m")) {
  hsi_metrics_5m <- terra::aggregate(hsi_metrics_1m, fact = coarse_res, fun = "mean", na.rm = TRUE)
}
if (exists("msi_metrics_1m")) {
  msi_metrics_5m <- terra::aggregate(msi_metrics_1m, fact = coarse_res, fun = "mean", na.rm = TRUE)
}
if (exists("lidar_metrics_1m")) {
  lidar_metrics_5m <- terra::aggregate(lidar_metrics_1m, fact = coarse_res, fun = "mean", na.rm = TRUE)
}

# Build the 5m fused product (unname() keeps your exact layer names!)
stacks_5m <- list()
if (exists("hsi_metrics_5m"))   stacks_5m$hsi   <- hsi_metrics_5m
if (exists("msi_metrics_5m"))   stacks_5m$msi   <- msi_metrics_5m
if (exists("lidar_metrics_5m")) stacks_5m$lidar <- lidar_metrics_5m

fused_metrics_5m <- terra::rast(unname(stacks_5m))

# Quick summary check
print(names(fused_metrics_1m))
cat(sprintf("1m Fused Stack: %d layers (%d x %d pixels)\n",
            terra::nlyr(fused_metrics_1m), nrow(fused_metrics_1m), ncol(fused_metrics_1m)))
cat(sprintf("%dm Fused Stack: %d layers (%d x %d pixels)\n",
            coarse_res, terra::nlyr(fused_metrics_5m), nrow(fused_metrics_5m), ncol(fused_metrics_5m)))

# If you did not rescale, you still need a fused product
# Make sure your 1m sensor stacks are populated first
# Above you would have something like this:
#   hsi_metrics_1m   <- c(...)
#   msi_metrics_1m   <- c(...)
#   lidar_metrics_1m <- c(...)

# You can check what you have quickly like this
hsi_metrics_1m
msi_metrics_1m
lidar_metrics_1m

# Combine whichever 1m sensor stacks exist into one fused 1m product (unname() keeps exact names!)
stacks_1m <- list()
if (exists("hsi_metrics_1m"))   stacks_1m$hsi   <- hsi_metrics_1m
if (exists("msi_metrics_1m"))   stacks_1m$msi   <- msi_metrics_1m
if (exists("lidar_metrics_1m")) stacks_1m$lidar <- lidar_metrics_1m

fused_metrics_1m <- terra::rast(unname(stacks_1m))

# Quick check of your 1m fused stack
print(names(fused_metrics_1m))
cat(sprintf("1m Fused Stack: %d layers (%d x %d pixels)\n",
            terra::nlyr(fused_metrics_1m), nrow(fused_metrics_1m), ncol(fused_metrics_1m)))

# Redundancy and collinearity check before classification

# Before classifying, let's check if any of your chosen bands, indices, or
# lidar metrics are telling the same story

# Choose which stack to inspect (e.g., 1m or 5m)
check_stack <- fused_metrics_1m  # Switch to fused_metrics_5m if you want to check the 5m stack

if (terra::nlyr(check_stack) > 1) {
  
  cand_df <- as.data.frame(check_stack, na.rm = TRUE)
  
  # 1. Pairwise Correlation Matrix (Flags |r| > 0.85)
  cor_mat <- round(cor(cand_df), 2)
  print("Pairwise Correlation Matrix:")
  print(cor_mat)
  
  high_cor <- which(abs(cor_mat) > 0.85 & upper.tri(cor_mat), arr.ind = TRUE)
  if (nrow(high_cor) > 0) {
    cat("\nHighly Correlated Variable Pairs (|r| > 0.85):\n") # You can change this threshold guideline
    for (row in seq_len(nrow(high_cor))) {
      v1 <- rownames(cor_mat)[high_cor[row, 1]]
      v2 <- colnames(cor_mat)[high_cor[row, 2]]
      cat(sprintf("  • %s  <-->  %s  (r = %.2f)\n", v1, v2, cor_mat[v1, v2]))
    }
  } else {
    cat("\nNo variable pairs exceed |r| > 0.85.\n") # Can change this threshold guideline here too
  }
  
  # Variance Inflation Factor (VIF) in Base R
  # Measures how strongly each variable is explained by ALL other variables combined.
  # Rule of thumb: VIF > 5 = moderate redundancy | VIF > 10 = high redundancy
  calc_vif <- function(df) {
    vif_vals <- sapply(names(df), function(target_var) {
      predictors <- setdiff(names(df), target_var)
      fml <- as.formula(paste(target_var, "~", paste(predictors, collapse = " + ")))
      r2  <- summary(lm(fml, data = df))$r.squared
      if (r2 >= 0.9999) return(Inf)
      return(round(1 / (1 - r2), 2))
    })
    sort(vif_vals, decreasing = TRUE)
  }
  
  print("Variance Inflation Factors (VIF):")
  print(calc_vif(cand_df))
  
  # Dendrogram
  # Variables joined below the red dashed line have |r| > 0.85
  var_dist <- as.dist(1 - abs(cor(cand_df)))
  plot(hclust(var_dist, method = "complete"),
       main = "Variable Redundancy Tree (Lower Branch = More Redundant)",
       xlab = "", sub = "", ylab = "1 - |Correlation|")
  abline(h = 0.15, col = "red", lty = 2)
  
} else {
  print("Only 1 layer in check_stack — skipping redundancy check.")
}

# Your turn!
# Do you want to prune redundant variables for a more parsimonious model?

# You can look at the flagged pairs, VIF scores, and dendrogram above.
# Do you have redundant metrics?
# E.g., redundant metrics below the red dashed line in the dendrogram?
# And you can play with the code to change the position of that red code.
# Maybe you choose to keep one variable based on ecological interpretability?

# To drop redundant variables from your fused stacks, uncomment and edit below:
# drop_vars <- c("zmean", "msi_red")  # <-- Replace with variables you want to remove
#
# fused_metrics_1m <- fused_metrics_1m[[setdiff(names(fused_metrics_1m), drop_vars)]]
# if (exists("fused_metrics_5m")) {
#   fused_metrics_5m <- fused_metrics_5m[[setdiff(names(fused_metrics_5m), drop_vars)]]
# }
#
# Check remaining layers:
# print(names(fused_metrics_1m))
# Make sure to repeat for desired resolutions if you have a bunch!

# Rule based classification ####

# Choose which spatial scale you want to use (1m or 5m in my example)
# Your turn!
# Switch between resolutions to see how scale changes your rules!
active_hsi   <- hsi_metrics_1m    # My options: hsi_metrics_1m, hsi_metrics_5m
active_lidar <- lidar_metrics_1m  # My options: lidar_metrics_1m, lidar_metrics_5m
active_fused <- fused_metrics_1m  # My options: fused_metrics_1m, fused_metrics_5m

# Example Target: Forest Structure & Canopy Vigor
#   1 = Tall, Healthy Canopy (Tall trees + high greenness)
#   2 = Tall, Stressed or Dead Canopy / Snags (Tall trees + lower greenness)
#   3 = Understory / Regenerating Sub-canopy (Medium height + green)
#   4 = Open Ground / Forest Gaps (Low height)

# Inspect distributions to choose sensible threshold cutoffs
# This exampleis for HSI NDVI and Z MAX
# Change to make them for your variables of interest!
hist(active_hsi[["hsi_ndvi"]], main = "HSI NDVI (2016)", xlab = "hsi_ndvi")
hist(active_lidar[["zmax"]],   main = "Max Canopy Height (2016)", xlab = "zmax (m)")

# Build the rule-based map using nested terra::ifel() statements
?ifel
rule_map_16 <- terra::ifel(active_lidar[["zmax"]] > 15 & active_hsi[["hsi_ndvi"]] >= 0.75, 1,
                           terra::ifel(active_lidar[["zmax"]] > 15 & active_hsi[["hsi_ndvi"]] <  0.75, 2,
                                       terra::ifel(active_lidar[["zmax"]] <= 15 & active_lidar[["zmax"]] > 2 & active_hsi[["hsi_ndvi"]] >= 0.50, 3, 4)))
# How do you interpret my code?
# Examine that before you modify it to match your goals

# Assign interpretable class labels
class_labels <- c(
  "Tall_Healthy_Canopy",
  "Tall_Stressed_or_Snag",
  "Understory_Subcanopy",
  "Ground_or_Gap"
)
class_colors <- c("#1b7837", "#d95f02", "#a6d854", "#f0f0f0")

levels(rule_map_16) <- data.frame(
  id    = 1:4,
  class = class_labels
)

# Plot the rule-based classification map
terra::plot(
  rule_map_16,
  col  = class_colors,
  main = "Worked Example of Rule-Based Classification"
)

# Quick area summary table (m2 and % cover)
rule_summary_16 <- terra::expanse(rule_map_16, unit = "m", byValue = TRUE)
rule_summary_16$percent <- round(rule_summary_16$area / sum(rule_summary_16$area) * 100, 2)
print(rule_summary_16)

# Class separability post hoc check
# Combine all candidate variables in active_fused and the rule-based class map into one data frame
rule_df_16       <- as.data.frame(c(active_fused, rule_map_16), na.rm = TRUE)
rule_df_16$class <- factor(rule_df_16$class, levels = class_labels)

# Plot a boxplot one variable at a time across the classes
# Use the arrows to navigate back and forth in the plotting area
for (v in names(active_fused)) {
  boxplot(
    rule_df_16[[v]] ~ rule_df_16$class,
    col  = class_colors,
    main = paste("Separability:", v),
    ylab = v,
    xlab = "",
    las  = 2 # Rotate class labels vertically so they don't overlap
  )
}

# Your turn! ###
# Maybe start by playing with the thresholds and rules above (or switching to *_5m!)
# Then modify the thresholds, variables, and class names above
# to build a rule-based classification for your chosen target!
# And please share your classification and boxplots

# K-means ####
# But now with a goal!

# Helper function to run k-means safely on any SpatRaster stack
run_kmeans_16 <- function(r_stack, k = 4, seed = 42) {
  set.seed(seed)
  vals  <- terra::values(r_stack, mat = TRUE)
  valid <- which(complete.cases(vals))
  
  km <- kmeans(vals[valid, ], centers = k, iter.max = 100, nstart = 10)
  
  out_r <- terra::rast(r_stack, nlyrs = 1)
  out_v <- rep(NA_integer_, terra::ncell(r_stack))
  out_v[valid] <- km$cluster
  terra::values(out_r) <- out_v
  names(out_r) <- "cluster"
  
  return(list(map = terra::as.factor(out_r), model = km))
}

# Choose your spatial scale (e.g., 1m or 5m)
# Your turn! Switch between resolutions to test how spatial scale affects clustering!
active_hsi   <- hsi_metrics_1m    
active_msi   <- msi_metrics_1m    
active_lidar <- lidar_metrics_1m  
active_fused <- fused_metrics_1m  

# Build standardized (z-score scaled) stacks
# K-means groups pixels by measuring straight-line (Euclidean) distance 
# between pixels across all input variables at once. 
# Without standardization, variables measured in larger numbers dominate that distance calculation.
scaled_hsi_16   <- terra::scale(active_hsi)
scaled_msi_16   <- terra::scale(active_msi)
scaled_lidar_16 <- terra::scale(active_lidar)
scaled_fused_16 <- terra::scale(active_fused)

# Run k-means separately and combined
# Choose k (number of clusters), and try different ones too
my_k <- 4

km_hsi_16   <- run_kmeans_16(scaled_hsi_16,   k = my_k, seed = 2026)
km_msi_16   <- run_kmeans_16(scaled_msi_16,   k = my_k, seed = 2026)
km_lidar_16 <- run_kmeans_16(scaled_lidar_16, k = my_k, seed = 2026)
km_fused_16 <- run_kmeans_16(scaled_fused_16, k = my_k, seed = 2026)

# Visual comparison across data sources
par(mfrow = c(2, 2)) # Unhash for a 2x2 layout
terra::plot(km_hsi_16$map,   main = "K-Means: Hyperspectral")
terra::plot(km_msi_16$map,   main = "K-Means: Multispectral")
terra::plot(km_lidar_16$map, main = "K-Means: Lidar")
terra::plot(km_fused_16$map, main = "K-Means: Data Fusion")
par(mfrow = c(1, 1))

# What do you see?
# Compare the 4 maps to the earlier rule-based map.
# What does spectral-only miss that lidar captures?
# What does lidar-only miss that spectral captures?
# How does the fused classification look?
# Oh, and please share your outputs!

# Assessing outcomes, stability, important variables

# Since we don't have labels, how do we know if our clusters are
# meaningful and reliable? 
# Let's do three quick checks on your winning classification!

# Your turn! 
# Based on your visual comparison above, which data source worked
# best for your target (HSI only, MSI only, lidar only, or data fusion)?
# Assign your winning stacks and model below — everything else will update automatically!
best_unscaled_16 <- active_fused     # My options: active_hsi, active_msi, active_lidar, active_fused
best_scaled_16   <- scaled_fused_16  # My options: scaled_hsi_16, scaled_msi_16, scaled_lidar_16, scaled_fused_16
best_model_16    <- km_fused_16      # My options: km_hsi_16, km_msi_16, km_lidar_16, km_fused_16
my_k             <- 4                # Match the k you used above

# What does each cluster actually represent?
# Check average values of the original (unscaled) features inside each cluster
zonal_means_16 <- terra::zonal(best_unscaled_16, best_model_16$map, fun = "mean", na.rm = TRUE)
print("Mean Feature Values per Cluster:")
print(zonal_means_16)

# Compare k-means clusters against your earlier rule-based map
# Note: Only runs if both maps are at the same spatial resolution, e.g., both 1m or both 5m
if (terra::ncell(rule_map_16) == terra::ncell(best_model_16$map)) {
  ct_16 <- terra::crosstab(c(rule_map_16, best_model_16$map))
  print("Cross-Tabulation: Rule-Based Classes (Rows) vs. K-Means Clusters (Cols):")
  print(ct_16)
} else {
  print("Skipping crosstab: rule_map_16 and best_model_16 are at different resolutions (1m vs. 5m).")
}
# Check separability across your new k-means clusters
# Code is for one variable at a time, so use the plot arrows to scroll back
km_df_16 <- as.data.frame(c(best_unscaled_16, best_model_16$map), na.rm = TRUE)
km_df_16$cluster <- as.factor(km_df_16$cluster)

for (v in names(best_unscaled_16)) {
  boxplot(
    km_df_16[[v]] ~ km_df_16$cluster,
    col  = terrain.colors(my_k),
    main = paste("Cluster Separation:", v),
    ylab = v,
    xlab = "Cluster ID"
  )
}
# You need to use the arrows to scroll through the plots again
# Based on the table and boxplots, what label would you assign to your clusters?

# Stability check: Does k-means give the same answer across random seeds?
# K-means starts with random cluster centers. If our clusters are distinct,
# different seeds should explain the same % of variance.
seeds <- 1:10

vals_mat <- terra::values(best_scaled_16, mat = TRUE)
vals_mat <- vals_mat[complete.cases(vals_mat), , drop = FALSE]

seed_check_16 <- lapply(seeds, function(s) {
  set.seed(s)
  km      <- kmeans(vals_mat, centers = my_k, iter.max = 100, nstart = 1)
  pct_var <- round(km$betweenss / km$totss * 100, 2)
  # Sort class percentages largest to smallest (since cluster IDs 1..k can swap names)
  sizes   <- sort(round(as.numeric(table(km$cluster)) / nrow(vals_mat) * 100, 1), decreasing = TRUE)
  c(seed = s, var_explained_pct = pct_var, class_pct = sizes)
})

seed_df_16 <- as.data.frame(do.call(rbind, seed_check_16))

# Check stability summary across 10 seeds
print(table(var_explained_pct = seed_df_16$var_explained_pct))

# Any unique solutions found?
print(unique(seed_df_16[, -1]))
# Q: Are the variance explained (%) and class percentages consistent? 
# What might it mean if they jump around?

# Which variables drove the clustering? (Variable Importance)
# We can run a quick one-way ANOVA for each variable across the clusters.
# A higher F-statistic means that variable separates the clusters more strongly!
# Note: Only runs if your winning stack has 2 or more variables!
if (terra::nlyr(best_scaled_16) > 1) {
  scaled_df_16 <- as.data.frame(c(best_scaled_16, best_model_16$map), na.rm = TRUE)
  scaled_df_16$cluster <- as.factor(scaled_df_16$cluster)
  
  f_scores_16 <- sapply(names(best_scaled_16), function(v) {
    as.numeric(oneway.test(scaled_df_16[[v]] ~ scaled_df_16$cluster, var.equal = TRUE)$statistic)
  })
  
  imp_df_16 <- data.frame(
    variable    = names(best_scaled_16),
    f_statistic = round(f_scores_16, 1)
  )
  imp_df_16 <- imp_df_16[order(-imp_df_16$f_statistic), ]
  print("Variable Importance Ranking (Higher F = Stronger Separation):")
  print(imp_df_16)
  
  par(mar = c(8, 4, 4, 2))
  barplot(imp_df_16$f_statistic, names.arg = imp_df_16$variable, las = 2,
          col = "steelblue", ylab = "ANOVA F-Statistic",
          main = "Which Variables Drove the Clusters?")
  par(mar = c(5, 4, 4, 2))
} else {
  print("Only 1 variable in best_scaled_16 — skipping multi-variable importance ranking.")
}

# Q: If you have multiple variables, which one had the lowest F-statistic?
# Try removing it from your stack and re-running
# A low F-statistic means a variable did not separate the dominant clusters.
# Removing noisy or uninformative variables can sharpen cluster boundaries 
# and can increase the percentage of variance explained.


# Image space versus feature space ####
# In image space, correlated bands or metrics can double-count the same signal.
# PCA transforms correlated layers into uncorrelated principal components (feature space).

# Your turn!
# Choose which scaled stack to compress with PCA
# Options:
#   - best_scaled_16 (Your winning feature stack earlier)
#   - terra::scale(hsi_16) (All raw hyperspectral bands)
#   - terra::scale(c(hsi_16, active_lidar)) (All raw HSI bands + your active LiDAR stack)
pca_input_16 <- best_scaled_16  # Modify here to test full HSI or another stack

# Check because PCA requires at least 2 input layers
if (terra::nlyr(pca_input_16) > 1) {
  
  # Fit PCA (scale. = FALSE because pca_input_16 is already Z-score scaled)
  pca_fit_16 <- terra::prcomp(pca_input_16, scale. = FALSE)
  print(summary(pca_fit_16)) # Inspect "Cumulative Proportion" of variance explained
  
  # Project raster into PCA feature space
  # Your turn! 
  # Come back and choose how many PCs to keep based on summary(pca_fit_16)
  # Must be between 2 and the total number of layers in pca_input_16
  n_pcs <- min(4, terra::nlyr(pca_input_16))  # Adjust the number of PCs here
  
  pca_rasters_16 <- terra::predict(pca_input_16, pca_fit_16, index = 1:n_pcs)
  terra::plot(pca_rasters_16, main = paste0("PCA Feature Space: PC", 1:n_pcs))
  
  # Run k-means in PCA Feature Space and compare against your earlier Image Space map
  km_pca_16 <- run_kmeans_16(pca_rasters_16, k = my_k, seed = 2026)
  
  par(mfrow = c(1, 2))
  terra::plot(best_model_16$map, main = "Image Space (Winning Model)")
  terra::plot(km_pca_16$map,     main = "PCA Feature Space")
  par(mfrow = c(1, 1))
  
  # How many PCs did you need to explain >90% of the variance in your stack?
  # What do the loadings tell you? (Weights of each original variable in each PC)
  print("PCA Loadings (Rotation Matrix):")
  print(round(pca_fit_16$rotation[, 1:n_pcs, drop = FALSE], 2))
  
  # Compare the two maps side-by-side: does PCA feature space look cleaner or
  # noisier than image space?
  # What happens if you switch pca_input_16 to include ALL raw HSI bands?
  
  # Cross-tabulate image versus feature space (only runs if both maps share the same grid)
  if (terra::ncell(best_model_16$map) == terra::ncell(km_pca_16$map)) {
    ct_pca <- as.matrix(terra::crosstab(c(best_model_16$map, km_pca_16$map)))
    print("Cross-Tabulation: Image Space (Rows) vs. PCA Space (Cols):")
    print(ct_pca)
    
    # Calculate overall % agreement (summing the best-matching cluster pairs)
    pct_match <- round(sum(apply(ct_pca, 1, max)) / sum(ct_pca) * 100, 2)
    cat(sprintf("Pixel-level agreement between Image Space and PCA Space: %.2f%%\n", pct_match))
  } else {
    print("Skipping crosstab: Image Space map and PCA map are at different spatial resolutions.")
  }
  
} else {
  print("PCA requires at least 2 input layers — add more variables to run PCA.")
}
# Check your console and plots and pick your best result

# Extract summary statistics and get outputs ready

# Choose your final map (Image space versus PCA feature space versus rule-based)
# My options: best_model_16$map, km_pca_16$map, rule_map_16
final_map_16 <- best_model_16$map  # Switch to your pick

# Assign meaningful ecological class names based on your Part 3 zonal means & boxplots
# Make sure the number of names matches my_k
my_class_names <- paste0("Class_", 1:my_k) # Replace with your actual names, e.g., c("Canopy", "Snag", "Understory", "Gap")

levels(final_map_16) <- data.frame(
  id    = 1:my_k,
  class = my_class_names
)

# Quick final map plot with your new class names
terra::plot(
  final_map_16,
  col  = terrain.colors(my_k),
  main = "My Best Classification"
)
# The goal is that this is analysis ready!
# And share your plot with the class please :)

# Extract summary statistics
# Calculate total area in square meters and hectares for each class
area_m2_16 <- terra::expanse(final_map_16, unit = "m",  byValue = TRUE)
area_ha_16 <- terra::expanse(final_map_16, unit = "ha", byValue = TRUE)

final_summary_16 <- data.frame(
  class         = area_ha_16$value,
  area_m2       = round(area_m2_16$area, 1),
  area_ha       = round(area_ha_16$area, 3),
  percent_cover = round(area_ha_16$area / sum(area_ha_16$area) * 100, 2)
)

# Area Summary
print(final_summary_16)

# Recompute zonal feature profiles directly from your chosen final_map_16
# Ensures profiles match even if you switched to km_pca_16$map or changed resolution!
if (terra::ncell(best_unscaled_16) == terra::ncell(final_map_16)) {
  final_profiles_16 <- terra::zonal(best_unscaled_16, final_map_16, fun = "mean", na.rm = TRUE)
  print("Final 2016 Ecological Class Profiles (Mean Values):")
  print(final_profiles_16)
}

# If you want: export analysis-ready raster and tables
# day4_out <- file.path(".", "rsdata", "day4_output")
# if (!dir.exists(day4_out)) dir.create(day4_out, recursive = TRUE)

# Customize the filenames below if you want to save and compare multiple runs!
# terra::writeRaster(final_map_16, file.path(day4_out, "HARV_2016_classified.tif"),      overwrite = TRUE)
# write.csv(final_summary_16,      file.path(day4_out, "HARV_2016_area_summary.csv"),     row.names = FALSE)
# if (exists("final_profiles_16")) {
#   write.csv(final_profiles_16,   file.path(day4_out, "HARV_2016_cluster_profiles.csv"), row.names = FALSE)
# }

# Export variable importance table if more than 1 variable was used
# if (exists("imp_df_16")) {
#   write.csv(imp_df_16, file.path(day4_out, "HARV_2016_variable_importance.csv"), row.names = FALSE)
# }

# Supervised classification ####
# Demonstration with pseudo training and validation data

# Since we don't have labeled data, let's generate realistic "pseudo-field plots"
# by sampling stratified points from one of your maps, adding some
# sensor/field noise, and splitting 70% for training and 30% for validation.

# Your turn! 
# Choose which map to use for your reference labels and which predictors to use!
# Rule-Based:     reference_map_16 <- rule_map_16       ; predictor_stack_16 <- best_unscaled_16
# Image K-Means:  reference_map_16 <- best_model_16$map ; predictor_stack_16 <- best_unscaled_16
# PCA K-Means:    reference_map_16 <- km_pca_16$map     ; predictor_stack_16 <- pca_rasters_16

reference_map_16   <- rule_map_16        # Change to test different options
predictor_stack_16 <- best_unscaled_16   # Change to match your predictors (e.g., best_unscaled_16 or pca_rasters_16)


# Generate stratified dummy reference points (e.g., 10 points per class)
set.seed(2026)
dummy_pts <- terra::spatSample(
  reference_map_16,
  size      = 10, # If you have a rare class, you will be forced to keep a small number here
  method    = "stratified",
  as.points = TRUE,
  na.rm     = TRUE
)
# How can you add code to visually assess these?

# Extract your predictors at those reference locations
extracted_vals <- terra::extract(predictor_stack_16, dummy_pts, ID = FALSE)

# Extract the first column cleanly regardless of whether it is named "class" or "cluster"
ref_df <- cbind(class = as.factor(as.data.frame(dummy_pts)[, 1]), extracted_vals)
ref_df <- na.omit(ref_df)

# Optional: Add slight random noise to predictors so models don't trivially
# reverse-engineer the exact hard cutoffs from your reference map!
for (col in names(predictor_stack_16)) {
  col_sd <- sd(ref_df[[col]])
  if (!is.na(col_sd) && col_sd > 0) {
    ref_df[[col]] <- ref_df[[col]] + rnorm(nrow(ref_df), mean = 0, sd = 0.15 * col_sd)
  }
}

# Split data 70:30 into Training and Validation sets
train_idx <- sample(seq_len(nrow(ref_df)), size = floor(0.7 * nrow(ref_df)))
train_df  <- ref_df[train_idx, ]
valid_df  <- ref_df[-train_idx, ]

cat("Training samples per class:\n");   print(table(train_df$class))
cat("Validation samples per class:\n"); print(table(valid_df$class))


# Fit the models

# Statistical approach: Multinomial Logistic Regression
stat_model <- nnet::multinom(class ~ ., data = train_df, trace = FALSE)

# Machine Learning approach: Random Forest
set.seed(2026)
rf_model <- randomForest::randomForest(
  class ~ .,
  data       = train_df,
  ntree      = 300,
  importance = TRUE
)
# How is this model working?
# What are these parameters doing? What happens when you change them?
?randomForest

# Model interpretation and diagnostics

# Statistical Model Native Output (Coefficients, P-values & AIC)
# Multinomial regression models the log-odds of each class relative to a baseline class.
# Note: Positive coefficients increase the odds of that class relative to Class 1 (baseline).

# Summarize the model
stat_sum <- summary(stat_model)
print(round(stat_sum$coefficients, 3))

# Calculate two-tailed p-values from Wald z-scores (coefficients / standard errors)
z_scores <- stat_sum$coefficients / stat_sum$standard.errors
p_values <- (1 - pnorm(abs(z_scores), 0, 1)) * 2

#Check statistical significance (P-values per class & predictor)
print(round(p_values, 4))
cat(sprintf("Model AIC (lower = better parsimonious fit): %.2f\n", AIC(stat_model)))
# How do you interpret this?
# How does this change as you change your model (e.g., make a more parsimonious model)

# Random Forest Native Output (Out-of-Bag Error & Permutation Importance)
# Random Forest holds out ~37% of samples per tree ("Out-of-Bag" / OOB) to estimate error internally.

#Random forest model summary
print(rf_model) # Prints internal OOB error rate and OOB confusion matrix

# Full native importance table:
# MeanDecreaseAccuracy: How much accuracy drops when a variable is randomly shuffled (often most reliable!)
# MeanDecreaseGini: How cleanly a variable splits tree nodes (can favour continuous/correlated variables)
# Check the documentation for more details (and there are a lot of RF papers!)
?importance

# Check importance
print(round(randomForest::importance(rf_model), 2))

# Independent accuracy assessment on held-out validation data
evaluate_classifier <- function(actual, predicted, model_name) {
  cm <- table(Predicted = predicted, Actual = actual)
  n  <- sum(cm)
  oa <- sum(diag(cm)) / n
  
  # Cohen's Kappa
  row_sums <- rowSums(cm)
  col_sums <- colSums(cm)
  expected <- sum(row_sums * col_sums) / (n^2)
  kappa    <- (oa - expected) / (1 - expected)
  
  # Producer's Accuracy (Sensitivity/Recall) & User's Accuracy (Precision)
  prod_acc <- round(diag(cm) / col_sums * 100, 1)
  user_acc <- round(diag(cm) / row_sums * 100, 1)
  
  cat(sprintf("\nACCURACY REPORT: %s\n", model_name))
  print(cm)
  cat(sprintf("Overall Accuracy: %.2f%% | Cohen's Kappa: %.3f\n", oa * 100, kappa))
  print(data.frame(Class = names(prod_acc), Producers_Acc_Pct = prod_acc, Users_Acc_Pct = user_acc))
}

stat_preds <- predict(stat_model, newdata = valid_df)
rf_preds   <- predict(rf_model,   newdata = valid_df)

evaluate_classifier(valid_df$class, stat_preds, "Statistical (Multinomial Logistic Regression)")
evaluate_classifier(valid_df$class, rf_preds,   "Machine Learning (Random Forest)")

# Visualize variable importance and response curves

# Random Forest: Permutation Accuracy (Type 1) vs. Gini Impurity (Type 2) ---
# Plotting both side-by-side shows whether accuracy-based and split-based rankings agree!
if (terra::nlyr(predictor_stack_16) > 1) {
  randomForest::varImpPlot(rf_model, main = "Random Forest Variable Importance (Accuracy vs. Gini)")
} else {
  barplot(rf_model$importance[, "MeanDecreaseAccuracy"],
          names.arg = rownames(rf_model$importance),
          col = "forestgreen", main = "RF Importance (Mean Decrease Accuracy)")
}

# Statistical Importance (Standardized Coefficients) ---
# Multiply raw |coefficients| by each predictor's SD for a fair, unit-free comparison
pred_sds   <- sapply(train_df[, -1, drop = FALSE], sd)
stat_coefs <- abs(coef(stat_model)[, -1, drop = FALSE])
stat_imp   <- sort(colMeans(sweep(stat_coefs, 2, pred_sds, "*")), decreasing = TRUE)


barplot(stat_imp, las = 2, col = "darkorange",
        ylab = "Standardized |Log-Odds Effect|",
        main = "Statistical Importance (Scaled Multinomial Coefficients)")

# Native partial dependence plot 
# Shows how random forest uses your top variable
# It is the marginal probability of predicting Class 1 across the range of your top predictor!
top_var     <- names(sort(rf_model$importance[, "MeanDecreaseAccuracy"], decreasing = TRUE))[1]
first_class <- levels(train_df$class)[1] # You can change the 1 here to see how it works for others too

randomForest::partialPlot(
  rf_model,
  pred.data   = train_df,
  x.var       = as.character(top_var),
  which.class = first_class,
  main        = paste("RF Partial Dependence for", first_class, ":", top_var),
  xlab        = top_var,
  ylab        = "Log-Odds Contribution"
)

# Wall-to-wall predictions
stat_map_16 <- terra::predict(predictor_stack_16, stat_model, na.rm = TRUE)
rf_map_16   <- terra::predict(predictor_stack_16, rf_model,   na.rm = TRUE)

# Dynamic color palette matching however many classes exist in reference_map_16
map_cols <- terrain.colors(nlevels(train_df$class))

# par(mfrow = c(1, 3)) # Unhash for a 1x3 layout
terra::plot(reference_map_16, col = map_cols, main = "Reference Map")
terra::plot(stat_map_16,      col = map_cols, main = "Statistical (Multinomial)")
terra::plot(rf_map_16,        col = map_cols, main = "Machine Learning (RF)")
par(mfrow = c(1, 1))
# Note that your reference map was defined earlier
# This is the "teacher" map chosen to sample dummy training points at the start of the supervised section

