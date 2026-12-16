#Day 2: Nov 11

# Practice:
# Basic functions (crop, reproject, mask, resample)
# Error correction approaches
# Noise and dimensionality reduction
# Assess preprocessing outcomes

# Today's goals
# Preprocessing basics
# Assessment
# Basic functions (crop, resample, etc)

# Let's load the libraries for today
library(terra) # https://rspatial.org/pkg/ 
library(lidR) # https://r-lidar.github.io/lidRbook/
library(RCSF)
library(gstat)
library(stats)
library(mgcv)
library(fastICA)
library(viridis)

# Load data ####

# We can point at our data folder using dot paths, assuming R project root
# The . represents current folder 
crop_dir <- file.path(".", "rsdata", "crop")

# Using the 2016 data for today
ms_path    <- file.path(crop_dir, "CROP_NEON_HARV_multispectral_2016.tif")
hsi_path   <- file.path(crop_dir, "CROP_NEON_HARV_hyperspectral_2016.tif")
lidar_path <- file.path(crop_dir, "CROP_NEON_HARV_lidar_2016.laz")

# Load data
ms_base  <- terra::rast(ms_path)
hsi_base <- terra::rast(hsi_path)
las_raw  <- lidR::readLAS(lidar_path)

# Quick check
ms_base
hsi_base
las_raw

# And quick plot
plot(ms_base)
plot(hsi_base[[10]])
plot(las_raw)

# Lidar data ####

# We are going to start by checking our data
print(las_raw)
las_check(las_raw) # confirms if data follow ASPRS LAS specifications

# Next, we are going to check ground classification
# If you recall from yesterday, the points had different values
table(las_raw$Classification) 

# Visualize transect as cross section
# Choose a Y-coordinate near the middle of your dataset
mid_y <- mean(las_raw$Y)

# Slice a 4-meter transect (2 metres on each side)
las_slice <- filter_poi(las_raw, Y >= (mid_y - 2) & Y <= (mid_y + 2))

# Plot the cross-section (X = distance along transect, Z = elevation)
# We color points by their Classification value
plot(las_slice$X, las_slice$Z,
     col = las_slice$Classification,
     pch = 20,
     cex = 0.5,
     xlab = "X Coordinate (Meters)",
     ylab = "Elevation (Z)",
     main = "Lidar point cloud cross section")

# Add legend
classes <- sort(unique(las_slice$Classification))
legend("topright", legend = classes, col = classes, pch = 20, title = "Class")
# https://higherlogicdownload.s3.amazonaws.com/ASPRS/9752340f-f766-5abd-193c-4813ddf7b704_file.pdf?X-Amz-Expires=3600&X-Amz-Security-Token=IQoJb3JpZ2luX2VjEPr%2F%2F%2F%2F%2F%2F%2F%2F%2F%2FwEaCXVzLWVhc3QtMSJHMEUCIQCLzAXV0WnVeYK2rW4LquJHpwFMlvL7prAfe8Fx4hnHegIgSgW4z13CzZOzF8NfT5xgV820kTFlGS2%2Fj8kjUR82i0oquAUIwv%2F%2F%2F%2F%2F%2F%2F%2F%2F%2FARAAGgwzODAzMzczNDA3MDYiDGHe91mv6%2BuYzKZ5ESqMBSSDlQvSXvwesi4pLuGGdc86uArSHmjj5gLZrkgA9S5OFD%2Bam5F0XMf%2Fos5WmHVANgscdohrb95wgYDxYRWNAjsL5bldVDLkSyOBhmY2BjjF796GEe6uSunZdp3kCZJwrxtzKzkBkmMDq%2FQjqLhPFLlhwk1DRMi8aCjzVlsR10gfyXxYV7oA%2FGnZ8IiBsc6UsXGiEx8DinJXbqNVcYGMRmg8kuZKHc2Os6haGvr%2B2328D4h%2BvUlRyb%2FX3Z0hgr8kLKcIZiqTUWh3ejI87EKQjylm%2BiZOEAIiJIZYerO0im%2FLG3kpWUsLWQZf%2BPnbVkeNLR%2BWwK%2BIRNITIaC6XSH7UXqho9R0gRMqTvv0MXJ8RReZB5hNmGY%2FDFdIB1sq1qNv9mozDjg3gWQQJIs4eGw%2F1ZRggNYpAfjlWDupXLtSz7BB0U8guiqiKt08aK3CMm3C7bxe04AwY6OnNySG9D%2F0KW3E0BnLZIskMkzVLTk8J%2BV5Erlznqi1ceENCmC0jD03XsBlNuLoHrtKhB%2FIn6eIWvCGtbZm1K6gaQA37GXghMBakg0HCziaEko4v8a%2FvoauusWIVM299rIqzQFFXNkPP%2BR%2B0Zf5481Os0MUys46zw7bjCohYvMvJmenI3TFvX3o8CQk9ag2JjuSCrzPWlat9EHVvJsbKOjOyOXvJ5vozNZrazHRY%2BFgYi7gSd1HGv6r5M5kP75vH%2FVDPf%2Bhiij7VP%2BTG%2FVsehcPOxinz90sc%2FAR5LVCb0F7vCh2%2B1n9zLk4osqUii6RY4p%2FnKCfRA4Anc3tORDtkE2MQNRfBsvjy6h23qhcoDDPfMIThvtJWgiH7yX7xTfFd7%2Bvzhuho9%2FkwoUxWhhwq%2Fab6OIRsFUwj6Sx1wY6sQHCoF1Hi4nZEIzXFvDeUtRsBW00FhwD2bVWyoIUw1XwaAzm%2BzsWPiiUjsbIajlAIsV%2FG67y9Jevbi65%2Fc9K39NwU2Y8fjw%2Fhoy5rnv8GyOs89LU%2FoxIWsc04Tiu5H%2F3tm8182JWDfbRsFcEAN%2BU2A6hVZ3GGMQC3eM8PtZyBBzDQ79d9Z8EcSrPJ3mIRHMfPt5VRueYtWTSUipq3kfXqNXe8WsMjkM5hPuNYdIyOOAAsDg%3D&X-Amz-Algorithm=AWS4-HMAC-SHA256&X-Amz-Credential=ASIAVRDO7IEROFJ5JQTY%2F20261105%2Fus-east-1%2Fs3%2Faws4_request&X-Amz-Date=20261105T104534Z&X-Amz-SignedHeaders=host&X-Amz-Signature=94bf628030a8a1c8996190dcd74bf2002cd574b0c897ed97e207505f55550259 

# Let's re-classify the points
las_classified <- classify_ground(las_raw, algorithm = csf())
?classify_ground

# And replot the same cross section
mid_y <- mean(las_classified$Y)
las_slice <- filter_poi(las_classified, Y >= (mid_y - 2) & Y <= (mid_y + 2))
plot(las_slice$X, las_slice$Z, 
     col = las_slice$Classification, 
     pch = 20, 
     cex = 0.5,
     xlab = "X Coordinate (Meters)", 
     ylab = "Elevation (Z)", 
     main = "Reclassified cross section")
classes <- sort(unique(las_slice$Classification))
legend("topright", legend = classes, col = classes, pch = 20, title = "Class")

# Now we are going to generate a DTM
# Approach 1: Triangulated Irregular Network (TIN)
# Fast, linear interpolation
dtm_tin <- grid_terrain(las_classified, res = 1, algorithm = tin())

# Approach 2: Inverse Distance Weighting (IDW) 
# Smoother, based on nearby neighbors
dtm_idw <- grid_terrain(las_classified, res = 1, algorithm = knnidw(k = 10, p = 2))

# Approach 3: Kriging 
#Statistical interpolation
dtm_kriging <- grid_terrain(las_classified, res = 1, algorithm = kriging(k = 10))

# Visual comparison of the three approaches
par(mfrow = c(1, 3))
plot(dtm_tin, col = terrain.colors(50), main = "TIN Approach")
plot(dtm_idw, col = terrain.colors(50), main = "KNN-IDW Approach")
plot(dtm_kriging, col = terrain.colors(50), main = "Kriging Approach")
par(mfrow = c(1, 1)) # reset plots

# Q: What happens if you change the parameters in these approaches?
# E.g., the NN in the IDW approach?
# Try it and plot different outcomes

# Now that we have a DTM, we can normalize the data
# I am moving forward with the IDW model
# But you can choose another one if you think there is a better option

# Subtract the terrain model from the point cloud
las_normalized <- normalize_height(las_classified, dtm_idw)

summary(las_normalized$Z) # Q: What should the values be here?

# Now we will filter out any outliers
# Goal is to remove extreme noise points (e.g., birds, clouds, pits)

# Approach 1: Simple percentile ceiling
# Instantly drops points below ground or above a static statistical ceiling.
z_ceil <- quantile(las_normalized$Z, 0.999)
las_simple <- lidR::filter_poi(las_normalized, Z >= 0 & Z <= z_ceil)

# Approach 2: Native lidR - Statistical Outlier Removal (SOR)
# Computes the average distance to k-nearest neighbors for each point.
# Points with distances greater than 'mult' times the standard deviation are flagged as noise.
?classify_noise
las_tagged_sor <- lidR::classify_noise(las_normalized, sor(k = 8, m = 3.0))
las_sor         <- lidR::filter_poi(las_tagged_sor, Classification != LASNOISE)

# Approach 3: Native lidR - Isolated Voxel Filter (IVF)
# Divides space into a grid of 3D boxes (voxels).
# If a voxel contains fewer than 'n' points, those points are flagged as isolated noise.
las_tagged_ivf <- lidR::classify_noise(las_normalized, ivf(res = 5, n = 3))
las_ivf         <- lidR::filter_poi(las_tagged_ivf, Classification != LASNOISE)

# Approach 4: Custom local spatial scan
# Projects points into a 2D spatial grid. 
# It computes the mean and standard deviation of Z for each cell.
# Points exceeding a Z-score threshold are dropped.
# This successfully catches high outliers while preserving complex topography.
grid_res <- 5.0  # 5-meter horizontal window
z_thresh <- 3.5  # Filter out points > 3.5 standard deviations from local cell mean

# Use lidR's pixel calculation to map local statistics
local_mean <- lidR::pixel_metrics(las_normalized, ~mean(Z), res = grid_res)
local_sd   <- lidR::pixel_metrics(las_normalized, ~sd(Z), res = grid_res)

# Extract local grid cell values for every point
point_xy   <- data.frame(X = las_normalized$X, Y = las_normalized$Y)
cell_mean_vals <- terra::extract(local_mean, point_xy)[, 2]
cell_sd_vals   <- terra::extract(local_sd, point_xy)[, 2]

# Calculate custom Z-score values
z_score_vals   <- abs(las_normalized$Z - cell_mean_vals) / cell_sd_vals

# Use lidR::add_attribute to register custom arrays into the LAS framework
las_normalized <- lidR::add_attribute(las_normalized, z_score_vals, "Z_Score")

# Filter out the local outliers
las_zscore  <- lidR::filter_poi(las_normalized, Z_Score <= z_thresh & Z >= 0)

# Now let's assess differences by comparing summary statistics
compile_stats <- function(las_obj, method_name) {
  data.frame(
    Method       = method_name,
    Total_Points = nrow(las_obj@data),
    Min_Z        = min(las_obj$Z),
    Max_Z        = max(las_obj$Z),
    Mean_Z       = mean(las_obj$Z),
    SD_Z         = sd(las_obj$Z)
  )
}

report_card <- rbind(
  compile_stats(las_normalized, "Raw Baseline"),
  compile_stats(las_simple,  "Percentile Ceiling"),
  compile_stats(las_sor,  "lidR SOR"),
  compile_stats(las_ivf,  "lidR IVF"),
  compile_stats(las_zscore,  "Custom Grid Z-Score")
)

print(report_card, row.names = FALSE)

# Visual comparison

# Open separate graphic canvas displays to compare cross-sectional canopy trends
#dev.new(noRStudioGD = TRUE)
par(mfrow = c(2, 2))
plot(las_simple$X, las_simple$Z, col = "black", pch = 4, cex = 0.3, 
     xlab = "Easting", ylab = "Elevation (m)", main = "Percentile Ceiling")
plot(las_sor$X, las_sor$Z, col = "navyblue", pch = 4, cex = 0.3, 
     xlab = "Easting", ylab = "Elevation (m)", main = "lidR SOR")
plot(las_ivf$X, las_ivf$Z, col = "darkgreen", pch = 4, cex = 0.3, 
     xlab = "Easting", ylab = "Elevation (m)", main = "lidR IVF")
plot(las_zscore$X, las_zscore$Z, col = "darkred", pch = 4, cex = 0.3, 
     xlab = "Easting", ylab = "Elevation (m)", main = "Custom Grid Z-Score")
par(mfrow = c(1, 1)) # reset plots

# Advanced diagnostic plot: Point attribution

# Create a master tracking data frame for all points in the raw dataset
all_points_df <- data.frame(
  X = las_normalized$X,
  Y = las_normalized$Y,
  Z = las_normalized$Z
)

# Add an internal unique ID to las_normalized and re-run your filters or match them.
raw_xyz <- paste(las_normalized$X, las_normalized$Y, las_normalized$Z)
simple_xyz  <- paste(las_simple$X, las_simple$Y, las_simple$Z)
sor_xyz  <- paste(las_sor$X, las_sor$Y, las_sor$Z)
ivf_xyz  <- paste(las_ivf$X, las_ivf$Y, las_ivf$Z)
zscore_xyz  <- paste(las_zscore$X, las_zscore$Y, las_zscore$Z)

# Create logical vectors checking presence in each approach
all_points_df$In_M1 <- raw_xyz %in% simple_xyz
all_points_df$In_M2 <- raw_xyz %in% sor_xyz
all_points_df$In_M3 <- raw_xyz %in% ivf_xyz
all_points_df$In_M4 <- raw_xyz %in% zscore_xyz

# Count how many approaches total retained each point
all_points_df$Overlap_Count <- with(all_points_df, In_M1 + In_M2 + In_M3 + In_M4)

# Define a helper function to assign colors based on your workshop criteria
get_point_colors <- function(df, active_method_logical) {
  # Subset to only the points included in this specific approach
  sub_df <- df[active_method_logical, ]
  
  # Black if shared by 2 or 3 approaches
  pt_cols <- rep("black", nrow(sub_df))
  
  # Light grey if shared by all 4 approaches
  pt_cols[sub_df$Overlap_Count == 4] <- "lightgray"
  
  # Red if only ncluded in this single approach
  pt_cols[sub_df$Overlap_Count == 1] <- "red"
  
  return(pt_cols)
}

# Plot
#dev.new(noRStudioGD = TRUE)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))

m1_data <- all_points_df[all_points_df$In_M1, ]
plot(m1_data$X, m1_data$Z, col = get_point_colors(all_points_df, all_points_df$In_M1),
     pch = 20, cex = 0.4, xlab = "Easting", ylab = "Elevation (m)", main = "Percentile Ceiling")

m2_data <- all_points_df[all_points_df$In_M2, ]
plot(m2_data$X, m2_data$Z, col = get_point_colors(all_points_df, all_points_df$In_M2),
     pch = 20, cex = 0.4, xlab = "Easting", ylab = "Elevation (m)", main = "lidR SOR")

m3_data <- all_points_df[all_points_df$In_M3, ]
plot(m3_data$X, m3_data$Z, col = get_point_colors(all_points_df, all_points_df$In_M3),
     pch = 20, cex = 0.4, xlab = "Easting", ylab = "Elevation (m)", main = "lidR IVF")

m4_data <- all_points_df[all_points_df$In_M4, ]
plot(m4_data$X, m4_data$Z, col = get_point_colors(all_points_df, all_points_df$In_M4),
     pch = 20, cex = 0.4, xlab = "Easting", ylab = "Elevation (m)", main = "Custom Grid Z-Score")
par(mfrow = c(1, 1)) # reset plots 

# Updated report card
# Build a separate summary frequency table from your master all_points_df tracking object
overlap_counts <- table(all_points_df$Overlap_Count)

# Extract values while handling potential missing counts (e.g., if a tier has 0 points)
count_tier_1 <- ifelse("1" %in% names(overlap_counts), overlap_counts[["1"]], 0) # Exclusive points
count_tier_2 <- ifelse("2" %in% names(overlap_counts), overlap_counts[["2"]], 0) # Shared by 2 approaches
count_tier_3 <- ifelse("3" %in% names(overlap_counts), overlap_counts[["3"]], 0) # Shared by 3 approaches
count_tier_4 <- ifelse("4" %in% names(overlap_counts), overlap_counts[["4"]], 0) # Universal Consensus

# Calculate total noise points rejected by all four
total_raw_count <- nrow(las_normalized@data)
count_tier_0    <- total_raw_count - nrow(all_points_df[all_points_df$Overlap_Count > 0, ])

# Compile and print
distribution_card <- data.frame(
  Overlap_Category           = c(
    "Dropped by all 4",
    "Kept by 1 approach",
    "Kept by 2 approaches",
    "Kept by 3 approaches",
    "Kept by 4 approaches"
  ),
  Point_Count                = c(count_tier_0, count_tier_1, count_tier_2, count_tier_3, count_tier_4),
  Percentage_of_Total_Cloud  = round(c(count_tier_0, count_tier_1, count_tier_2, count_tier_3, count_tier_4) / total_raw_count * 100, 2)
)
print(distribution_card, row.names = FALSE)

#Canopy height model (CHM)

col_palette <- height.colors(50) # Define colours

# Q: How does this work?
?rasterize_canopy

# Pit-Free Algorithm
# Best for preventing artificial deep "pits" within individual tree crowns
chm_pitfree <- rasterize_canopy(las_ivf, res = 0.5, 
                                algorithm = pitfree(thresholds = c(0, 10, 20), 
                                                    max_edge = c(0, 1.5)))

# Spike-Free Algorithm
# Smooths out harsh data spikes based on your local point spacing
chm_spikefree <- rasterize_canopy(las_ivf, res = 0.5, algorithm = spikefree(1.5))


# Plot
par(mfrow = c(1, 2))
plot(chm_pitfree, col = col_palette, main = "Pit-Free CHM (from las_ivf)")
plot(chm_spikefree, col = col_palette, main = "Spike-Free CHM (from las_ivf)")
par(mfrow = c(1, 1)) # reset plots 

# Multispectral ####

# Spectral error correction (need to deal with that artifact!)

# First try with a moving window smoothing to blur harsh mosaicking borders and curves

# Q: How does focal work?
?focal

# Compute multiple windows to find the sweet spot between stitching artifact suppression and edge blur
ms_smooth_3x3 <- terra::focal(ms_base, w = 3, fun = mean, na.rm = TRUE)
ms_smooth_5x5 <- terra::focal(ms_base, w = 5, fun = mean, na.rm = TRUE)
ms_smooth_7x7 <- terra::focal(ms_base, w = 7, fun = mean, na.rm = TRUE)

# Preserve naming conventions
names(ms_smooth_3x3) <- names(ms_base)
names(ms_smooth_5x5) <- names(ms_base)
names(ms_smooth_7x7) <- names(ms_base)

# Colour tuning
ms_sample <- terra::spatSample(ms_base, size = 10000, method = "regular", na.rm = TRUE, values = TRUE)
ms_min_clip <- apply(ms_sample, 2, quantile, probs = 0.02, na.rm = TRUE)
ms_max_clip <- apply(ms_sample, 2, quantile, probs = 0.98, na.rm = TRUE)

# Plot
#while(!is.null(dev.list())) dev.off() # Clear plotting parameters
par(mfrow = c(2, 2), mar = c(4, 4, 3, 2)) 
plotRGB(ms_base,       zlim = c(mean(ms_min_clip), mean(ms_max_clip)), axes = TRUE)
plotRGB(ms_smooth_3x3, zlim = c(mean(ms_min_clip), mean(ms_max_clip)), axes = TRUE)
plotRGB(ms_smooth_5x5, zlim = c(mean(ms_min_clip), mean(ms_max_clip)), axes = TRUE)
plotRGB(ms_smooth_7x7, zlim = c(mean(ms_min_clip), mean(ms_max_clip)), axes = TRUE)
par(mfrow = c(1, 1)) # reset plots
# Q: what do the plots show?
# This is not quite solving our problem, and it is creating a new one
# Let's try a different approach
  
# Next attempt: isolate the dark flightline artifact by setting a threshold on the blue band
# Deep shadows/artifacts drop significantly in the blue spectrum
artifact_mask <- ms_base$blue < 75

# Split the original image into two separate spatial zones
cat("   • Splitting dataset into standalone flightline zones...\n")
zone_artifact <- terra::mask(ms_base, artifact_mask, maskvalues = FALSE)
zone_reference <- terra::mask(ms_base, artifact_mask, maskvalues = TRUE)

# Perform linear histogram equalization matching across the zones
# We extract the mean and standard deviation of the sunny reference forest...
ref_mean <- terra::global(zone_reference, "mean", na.rm = TRUE)
ref_sd   <- terra::global(zone_reference, "sd", na.rm = TRUE)

# ...and the dark artifact zone
art_mean <- terra::global(zone_artifact, "mean", na.rm = TRUE)
art_sd   <- terra::global(zone_artifact, "sd", na.rm = TRUE)

# Apply a gain-and-offset multiplier to force the artifact to match the reference forest
# This is a type of Balance Contrast Enhancement (BCE)
zone_artifact_balanced <- ms_base # create placeholder copy
for(b in 1:terra::nlyr(ms_base)) {
  gain   <- ref_sd[b, 1] / max(art_sd[b, 1], 0.001)
  offset <- ref_mean[b, 1] - (art_mean[b, 1] * gain)
  
  # Calibrate the specific layer array within the mask boundary
  zone_artifact_balanced[[b]] <- (zone_artifact[[b]] * gain) + offset
}

# Merge the balanced artifact back into the master image

# Q: what is cover doing here?
?cover

ms_balanced <- terra::cover(zone_reference, zone_artifact_balanced)

# Then we are going to try some moving window smoothing 
ms_smooth_3x3 <- terra::focal(ms_balanced, w = 3, fun = mean)
ms_smooth_5x5 <- terra::focal(ms_balanced, w = 5, fun = mean)
ms_smooth_7x7 <- terra::focal(ms_balanced, w = 7, fun = mean)

names(ms_smooth_3x3) <- names(ms_base)
names(ms_smooth_5x5) <- names(ms_base)
names(ms_smooth_7x7) <- names(ms_base)

# And plot
#while(!is.null(dev.list())) dev.off()
par(mfrow = c(2, 2), mar = c(4, 4, 3, 2))
plotRGB(ms_balanced,   stretch = "lin", axes = TRUE)
plotRGB(ms_smooth_3x3, stretch = "lin", axes = TRUE)
plotRGB(ms_smooth_5x5, stretch = "lin", axes = TRUE)
plotRGB(ms_smooth_7x7, stretch = "lin", axes = TRUE)
par(mfrow = c(1, 1)) # reset plots
# Q: what do the plots show?

# Let's try some postprocessing using a colour balancing function
# This is a type of spatial trend removal and illumination balancing 
# Often referred to as empirical line calibration
fast_balance_rgb <- function(img, num_samples = 5000) {
  band_names <- names(img)
  
  # Sample a small subset of points
  set.seed(2026)
  sampled_df <- spatSample(img, size = num_samples, method = "random", xy = TRUE, na.rm = TRUE)
  names(sampled_df)[1:2] <- c("x", "y") 
  
  # Create spatial coordinate rasters
  xy_rast <- c(init(img, "x"), init(img, "y"))
  names(xy_rast) <- c("x", "y")
  
  # Determine max range scaling automatically, but force standard bit depth if it looks standard
  max_val <- max(global(img, "max", na.rm = TRUE)[, 1], na.rm = TRUE)
  upper_clamp <- if (max_val <= 1.0) 1.0 else 255
  
  corrected_layers <- list()
  
  for (band in band_names[1:3]) {
    # Fit a smooth 2nd-degree polynomial trend surface
    model <- lm(as.formula(paste0("`", band, "` ~ poly(x, y, degree = 2, raw = TRUE)")), data = sampled_df)
    
    # Predict onto the coordinate raster to keep it a SpatRaster
    trend_surface <- predict(xy_rast, model)
    
    # Calculate baseline target value
    global_baseline <- median(sampled_df[[band]], na.rm = TRUE)
    
    # Remove the trend and add back the baseline
    corrected_band <- img[[band]] - trend_surface + global_baseline
    
    # FIX: Clamp strictly AFTER all math operations to make sure no value exceeds upper_clamp
    corrected_layers[[band]] <- clamp(corrected_band, lower = 0, upper = upper_clamp)
  }
  
  # Combine the list elements back into a true multi-band SpatRaster
  output_img <- rast(corrected_layers)
  names(output_img) <- band_names[1:3]
  
  return(output_img)
}

# Now run it...
ms_balanced_fixed   <- fast_balance_rgb(ms_balanced)
ms_smooth_3x3_fixed <- fast_balance_rgb(ms_smooth_3x3)
ms_smooth_5x5_fixed <- fast_balance_rgb(ms_smooth_5x5)
ms_smooth_7x7_fixed <- fast_balance_rgb(ms_smooth_7x7)

# And plot it...
par(mfrow = c(2, 2), mar = c(4, 4, 3, 2))
get_scale <- function(img) {
  if (max(global(img, "max", na.rm = TRUE)[, 1], na.rm = TRUE) <= 1.0) 1 else 255
}
plotRGB(ms_balanced_fixed, r = 1, g = 2, b = 3, scale = get_scale(ms_balanced_fixed))
plotRGB(ms_smooth_3x3_fixed, r = 1, g = 2, b = 3, scale = get_scale(ms_smooth_3x3_fixed))
plotRGB(ms_smooth_5x5_fixed, r = 1, g = 2, b = 3, scale = get_scale(ms_smooth_5x5_fixed))
plotRGB(ms_smooth_7x7_fixed, r = 1, g = 2, b = 3, scale = get_scale(ms_smooth_7x7_fixed))
par(mfrow = c(1, 1)) # reset plots
# Q: what do you see in the plots?
# To me, this made the images too green
# The model is overcorrecting
# Let's try a spatial distance weight matrix to focus on the bottom-right

# Localized region balancing function
# It kind of acts like a digital gradient mask in photo-editing software
# This isolates the distortion and smoothly dissolves the correction outwards
local_balance_rgb <- function(img, num_samples = 5000) {
  band_names <- names(img)
  
  # Sample points to calculate the trend surface
  set.seed(2026)
  sampled_df <- spatSample(img, size = num_samples, method = "random", xy = TRUE, na.rm = TRUE)
  names(sampled_df)[1:2] <- c("x", "y") 
  
  # Create coordinate rasters
  x_rast <- init(img, "x")
  y_rast <- init(img, "y")
  xy_rast <- c(x_rast, y_rast)
  names(xy_rast) <- c("x", "y")
  
  # Determine bounds for localized masking
  ext_img <- ext(img)
  x_min <- ext_img[1]
  y_min <- ext_img[3]
  x_max <- ext_img[2]
  y_max <- ext_img[4]
  
  # Calculate normalized distance from the absolute bottom-left corner (0 = corner, 1 = far edge)
  # This creates a perfect diagonal gradient fading out from the bottom-left
  dist_from_corner <- sqrt((x_rast - x_min)^2 + (y_rast - y_min)^2)
  max_dist <- sqrt((x_max - x_min)^2 + (y_max - y_min)^2)
  norm_dist <- dist_from_corner / max_dist
  
  # Create a weights map: 1 at bottom-left corner, drops off smoothly to 0
  # Change the exponent (e.g., 2 or 3) to shrink the correction area tighter to the corner
  correction_weight <- clamp(1 - (norm_dist * 2), lower = 0, upper = 1) 
  
  max_val <- max(global(img, "max", na.rm = TRUE)[, 1], na.rm = TRUE)
  upper_clamp <- if (max_val <= 1.0) 1.0 else 255
  
  corrected_layers <- list()
  
  for (band in band_names[1:3]) {
    # Fit the polynomial model to find the trend
    model <- lm(as.formula(paste0("`", band, "` ~ poly(x, y, degree = 2, raw = TRUE)")), data = sampled_df)
    trend_surface <- predict(xy_rast, model)
    global_baseline <- median(sampled_df[[band]], na.rm = TRUE)
    
    # Calculate what the fully balanced band would look like
    fully_corrected <- img[[band]] - trend_surface + global_baseline
    
    # Blended approach: original values * (1 - weight) + corrected values * weight
    blended_band <- (img[[band]] * (1 - correction_weight)) + (fully_corrected * correction_weight)
    
    corrected_layers[[band]] <- clamp(blended_band, lower = 0, upper = upper_clamp)
  }
  
  output_img <- rast(corrected_layers)
  names(output_img) <- band_names[1:3]
  
  return(output_img)
}

# And execute the code...
ms_balanced_fixed   <- local_balance_rgb(ms_balanced)
ms_smooth_3x3_fixed <- local_balance_rgb(ms_smooth_3x3)
ms_smooth_5x5_fixed <- local_balance_rgb(ms_smooth_5x5)
ms_smooth_7x7_fixed <- local_balance_rgb(ms_smooth_7x7)

# And plot the code
par(mfrow = c(2, 2), mar = c(4, 4, 3, 2))
get_scale <- function(img) {
  if (max(global(img, "max", na.rm = TRUE)[, 1], na.rm = TRUE) <= 1.0) 1 else 255
}
plotRGB(ms_balanced_fixed, r = 1, g = 2, b = 3, scale = get_scale(ms_balanced_fixed))
plotRGB(ms_smooth_3x3_fixed, r = 1, g = 2, b = 3, scale = get_scale(ms_smooth_3x3_fixed))
plotRGB(ms_smooth_5x5_fixed, r = 1, g = 2, b = 3, scale = get_scale(ms_smooth_5x5_fixed))
plotRGB(ms_smooth_7x7_fixed, r = 1, g = 2, b = 3, scale = get_scale(ms_smooth_7x7_fixed))
par(mfrow = c(1, 1)) # reset plots
# This is also quite green

# Let's go back to my original workflow with the mask
# Do I need to do this? I have the code above, and yes, sometimes I re-run things...
artifact_mask <- ms_base$blue < 75

zone_artifact <- terra::mask(ms_base, artifact_mask, maskvalues = FALSE)
zone_reference <- terra::mask(ms_base, artifact_mask, maskvalues = TRUE)

ref_mean <- terra::global(zone_reference, "mean", na.rm = TRUE)
ref_sd   <- terra::global(zone_reference, "sd", na.rm = TRUE)
art_mean <- terra::global(zone_artifact, "mean", na.rm = TRUE)
art_sd   <- terra::global(zone_artifact, "sd", na.rm = TRUE)

# Adjust illumination gains and offsets
zone_artifact_balanced <- ms_base 
for(b in 1:terra::nlyr(ms_base)) {
  gain   <- ref_sd[b, 1] / max(art_sd[b, 1], 0.001)
  offset <- ref_mean[b, 1] - (art_mean[b, 1] * gain)
  zone_artifact_balanced[[b]] <- (zone_artifact[[b]] * gain) + offset
}

ms_balanced <- terra::cover(zone_reference, zone_artifact_balanced)

# New step! Try to tone down the bottom-left green overcorrection
# Get image boundaries to target the bottom-left corner
ext_img <- ext(ms_balanced)
x_rast  <- init(ms_balanced, "x")
y_rast  <- init(ms_balanced, "y")

# Calculate distance from absolute bottom-left corner
dist_from_corner <- sqrt((x_rast - ext_img$xmin)^2 + (y_rast - ext_img$ymin)^2)
max_dist         <- sqrt((ext_img$xmax - ext_img$xmin)^2 + (ext_img$ymax - ext_img$ymin)^2)
norm_dist        <- dist_from_corner / max_dist

# Create a smooth spatial blending weight (1 at bottom-left corner, fading to 0)
# Adjust the multiplier (1.5) to change how far the green-reduction reaches
green_mask <- clamp(1 - (norm_dist * 1.5), lower = 0, upper = 1)

# Define the green attenuation factor (e.g., 0.82 reduces green intensity by 18%)
green_dampen_factor <- 0.82
# If it's still too green, lower this value (e.g., to 0.78); if too purple, raise it (e.g., to 0.88)
# You can go back up and play around with this and re-run

# Apply the targeted dampening specifically to the green band (Layer 2)
# Blend the dampened green with the original green based on our corner mask
original_green  <- ms_balanced[[2]]
dampened_green  = original_green * green_dampen_factor
ms_balanced[[2]] <- (original_green * (1 - green_mask)) + (dampened_green * green_mask)

# Apply moving matrix windows to eliminate stitching seams
ms_smooth_3x3 <- terra::focal(ms_balanced, w = 3, fun = mean)
ms_smooth_5x5 <- terra::focal(ms_balanced, w = 5, fun = mean)
ms_smooth_7x7 <- terra::focal(ms_balanced, w = 7, fun = mean)

names(ms_smooth_3x3) <- names(ms_base)
names(ms_smooth_5x5) <- names(ms_base)
names(ms_smooth_7x7) <- names(ms_base)

# And, as usual, plot
par(mfrow = c(2, 2), mar = c(4, 4, 3, 2))
plotRGB(ms_balanced,   stretch = "lin", axes = TRUE)
plotRGB(ms_smooth_3x3, stretch = "lin", axes = TRUE)
plotRGB(ms_smooth_5x5, stretch = "lin", axes = TRUE)
plotRGB(ms_smooth_7x7, stretch = "lin", axes = TRUE)
par(mfrow = c(1, 1)) # reset plots
# Now this went too purple,
# You can go up and play with that parameter from earlier
# But let's try a histogram matching approach

#OG workflow again
artifact_mask <- ms_base$blue < 75
zone_artifact <- terra::mask(ms_base, artifact_mask, maskvalues = FALSE)
zone_reference <- terra::mask(ms_base, artifact_mask, maskvalues = TRUE)
ref_mean <- terra::global(zone_reference, "mean", na.rm = TRUE)
ref_sd   <- terra::global(zone_reference, "sd", na.rm = TRUE)
art_mean <- terra::global(zone_artifact, "mean", na.rm = TRUE)
art_sd   <- terra::global(zone_artifact, "sd", na.rm = TRUE)
zone_artifact_balanced <- ms_base 
for(b in 1:terra::nlyr(ms_base)) {
  gain   <- ref_sd[b, 1] / max(art_sd[b, 1], 0.001)
  offset <- ref_mean[b, 1] - (art_mean[b, 1] * gain)
  zone_artifact_balanced[[b]] <- (zone_artifact[[b]] * gain) + offset
}
ms_balanced <- terra::cover(zone_reference, zone_artifact_balanced)

# But now with sliders!
e <- ext(ms_balanced)
x_split <- e$xmin + (e$xmax - e$xmin) * 0.35
y_split <- e$ymin + (e$ymax - e$ymin) * 0.35

xy_coords <- crds(ms_balanced)
idx_art_zone <- which(xy_coords[, 1] <= x_split & xy_coords[, 2] <= y_split)
idx_ref_zone <- which(xy_coords[, 1] > x_split  & xy_coords[, 2] > y_split)

ms_balanced_dynamic <- ms_balanced

# Colour control sliders
# --------------------------------------------------------------------------
# 1.0 = 100% matched colour (too purple)
# 0.0 = 100% original colour (too green)
# Use values in between (e.g., 0.50) to find the perfect midpoint!
# --------------------------------------------------------------------------
blend_R <- 1.00  # Red channel blending factor
blend_G <- 0.15  # Green channel blending factor; LOWER this if it's too green, RAISE if too purple
blend_B <- 0.10  # Blue channel blending factor; LOWER this if it's too blue/purple

# Map the channels to a simple list vector for the loop
blend_factors <- c(blend_R, blend_G, blend_B)
for (b in 1:terra::nlyr(ms_balanced)) {
  vals_art_all <- ms_balanced[[b]][idx_art_zone][, 1]
  vals_ref_all <- ms_balanced[[b]][idx_ref_zone][, 1]
  
  vals_art_clean <- na.omit(vals_art_all)
  vals_ref_clean <- na.omit(vals_ref_all)
  
  if (length(vals_art_clean) > 10 & length(vals_ref_clean) > 10) {
    art_sorted <- sort(vals_art_clean)
    ref_sorted <- sort(vals_ref_clean)
    
    ecdf_art     <- ecdf(art_sorted)
    matched_vals <- quantile(ref_sorted, probs = ecdf_art(vals_art_all))
    
    # ----------------------------------------------------------------------
    # THE BLENDING MATH
    # ----------------------------------------------------------------------
    # We mix the original values and the perfectly matched values together
    current_blend <- blend_factors[b]
    final_zone_vals <- (vals_art_all * (1 - current_blend)) + (as.numeric(matched_vals) * current_blend)
    
    # Assign back to the raster structure safely
    ms_balanced_dynamic[[b]][idx_art_zone] <- final_zone_vals
  }
}

ms_balanced <- ms_balanced_dynamic

# Moving window smoothing
ms_smooth_3x3 <- terra::focal(ms_balanced, w = 3, fun = mean)
ms_smooth_5x5 <- terra::focal(ms_balanced, w = 5, fun = mean)
ms_smooth_7x7 <- terra::focal(ms_balanced, w = 7, fun = mean)

names(ms_smooth_3x3) <- names(ms_base)
names(ms_smooth_5x5) <- names(ms_base)
names(ms_smooth_7x7) <- names(ms_base)


# Plot
par(mfrow = c(2, 2), mar = c(4, 4, 3, 2))
plotRGB(ms_balanced,   stretch = "lin", axes = TRUE)
plotRGB(ms_smooth_3x3, stretch = "lin", axes = TRUE)
plotRGB(ms_smooth_5x5, stretch = "lin", axes = TRUE)
plotRGB(ms_smooth_7x7, stretch = "lin", axes = TRUE)
par(mfrow = c(1, 1)) # reset plots

#Hyperspectral ####

#check
print(hsi_base)
num_bands <- terra::nlyr(hsi_base)
num_bands

# Let's visualize the mean spectra 
# Extract values
hsi_mean_profile <- terra::global(hsi_base, "mean", na.rm = TRUE)[, 1]
num_bands        <- terra::nlyr(hsi_base)

# Map band indices to wavelengths
wavelengths <- seq(380, 2510, length.out = num_bands)

# Let's build plot
plot(wavelengths, hsi_mean_profile, type = "n",
     xlab = "Wavelength (nm)", ylab = "Mean Reflectance", 
     xaxt = "n")
axis(1, at = seq(400, 2400, by = 200))
lines(wavelengths, hsi_mean_profile, col = "darkgreen", lwd = 2)

# How can we identify bad bands?

# Let's use a metadata-driven band assessment as a starting point
meta_path <- "C:/Users/rakuz6966/OneDrive - Norwegian University of Life Sciences/Documents/rforrs2026/rsmetadata/METADATA_SPECTRAL_NEON_HARV_hyperspectral_2016.txt"
meta_lines <- readLines(meta_path, warn = FALSE)

# Filter out empty lines
clean_lines <- meta_lines[trimws(meta_lines) != ""]

# Locate the line that contains our column names
header_idx <- grep("wave|band|bbl", clean_lines, ignore.case = TRUE)[1]
header_words <- unlist(strsplit(tolower(clean_lines[header_idx]), "\\s+|\\t+|,|;"))

# Locate which columns hold the target information
wl_col  <- grep("wave", header_words)[1]
bbl_col <- grep("bbl|bad|qual", header_words)[1]

# Default columns if names are completely missing or unlabelled
if(is.na(wl_col))  wl_col  <- 1
if(is.na(bbl_col)) bbl_col <- 2

# Process rows below the header
data_lines <- clean_lines[(header_idx + 1):length(clean_lines)]
wavelengths_list <- c()
is_bad_list      <- c()
for (i in 1:length(data_lines)) {
  row_elements <- unlist(strsplit(trimws(data_lines[i]), "\\s+|\\t+|,|;"))

  # Ensure the row has numbers
  if(length(row_elements) >= max(wl_col, bbl_col) && !is.na(as.numeric(row_elements[wl_col]))) {
    wavelengths_list <- c(wavelengths_list, as.numeric(row_elements[wl_col]))

    # Track the bad band list (BBL) using a standard convention: 0 = bad band
    bbl_val <- as.numeric(row_elements[bbl_col])
    is_bad_list <- c(is_bad_list, (!is.na(bbl_val) && bbl_val == 0))
  }
}

wavelengths <- wavelengths_list
is_bad_band <- is_bad_list

# Verify array length matches your actual image layers
hsi_mean_profile <- terra::global(hsi_base, "mean", na.rm = TRUE)[, 1]
if(length(wavelengths) != length(hsi_mean_profile)) {
  cat("   ⚠️ Dimensions mismatched. Syncing indices directly to image band counts.\n")
  wavelengths <- seq(380, 2510, length.out = length(hsi_mean_profile))

  # Fallback: If metadata parsing failed, use an empirical threshold on the profile itself
  # Bands are flagged if reflectance drops near 0 or experiences high-frequency spikes
  rolling_noise <- abs(c(0, diff(hsi_mean_profile)))
  is_bad_band   <- (hsi_mean_profile < 150) | (rolling_noise > quantile(rolling_noise, 0.93))
}
# Convert TRUE/FALSE flags into discrete plotting bounding boxes
bad_rle    <- rle(is_bad_band)
end_idx    <- cumsum(bad_rle$lengths)
start_idx  <- c(1, end_idx[-length(end_idx)] + 1)
bad_blocks <- data.frame(Start = start_idx[bad_rle$values], End = end_idx[bad_rle$values])

# And plot...
plot(wavelengths, hsi_mean_profile, type = "n",
     xlab = "Wavelength (nm)", ylab = "Mean Reflectance",
     main = "Robust Metadata-Driven Noise Zone Delineation")
if(nrow(bad_blocks) > 0) {
  for(i in 1:nrow(bad_blocks)) {
    rect(wavelengths[bad_blocks$Start[i]], min(hsi_mean_profile) - 200,
         wavelengths[bad_blocks$End[i]], max(hsi_mean_profile) + 200,
         col = rgb(0.8, 0.2, 0.2, 0.15), border = NA)
  }
}
lines(wavelengths, hsi_mean_profile, col = "darkgreen", lwd = 2.5)
legend("topright", legend = c("Mean Reflectance", "Bad Bands"),
       col = c("darkgreen", rgb(0.8, 0.2, 0.2, 0.3)), lwd = c(2.5, NA),
       fill = c(NA, rgb(0.8, 0.2, 0.2, 0.15)), border = NA, bty = "n")


#Metadata report card
# Calculate the run-length encoding parameters for structural grouping
bad_blocks_summary <- data.frame(
  Block_ID      = 1:nrow(bad_blocks),
  Start_Band_ID = bad_blocks$Start,
  End_Band_ID   = bad_blocks$End,
  Start_WL_nm   = round(wavelengths[bad_blocks$Start], 1),
  End_WL_nm     = round(wavelengths[bad_blocks$End], 1)
)

# Dynamically calculate the physical spectral space covered by each bad block
bad_blocks_summary$Band_Count   <- (bad_blocks_summary$End_Band_ID - bad_blocks_summary$Start_Band_ID) + 1
bad_blocks_summary$Width_nm     <- round(bad_blocks_summary$End_WL_nm - bad_blocks_summary$Start_WL_nm, 1)

# Add interpretation (most likely explanations)
bad_blocks_summary$Metadata_Status <- sapply(1:nrow(bad_blocks_summary), function(i) {
  mid_wl <- (bad_blocks_summary$Start_WL_nm[i] + bad_blocks_summary$End_WL_nm[i]) / 2

  if (mid_wl < 430) {
    return("Sensor Edge Noise (UV/Blue Scattering)")
  } else if (mid_wl >= 1340 && mid_wl <= 1470) {
    return("Atmospheric Absorption Window (H2O / Water Vapor)")
  } else if (mid_wl >= 1800 && mid_wl <= 1960) {
    return("Atmospheric Absorption Window & Heavy Sensor Artifacts")
  } else if (mid_wl > 2400) {
    return("Sensor Edge Noise (Far-Infrared Noise Fringe)")
  } else {
    return("Flagged by Instrument Diagnostic (Low Signal-to-Noise)")
  }
})

# Print standard scannable table matrix to the workspace console
print(bad_blocks_summary, row.names = FALSE)

# Print a global summary metrics printout
total_bad_bands <- sum(bad_blocks_summary$Band_Count)
pct_retained    <- round(((length(wavelengths) - total_bad_bands) / length(wavelengths)) * 100, 1)

# Where does this leave us?
cat(sprintf("Total instrument bands evaluated: %s\n", length(wavelengths)))
cat(sprintf("Total bands flagged for exclusion:  %s\n", total_bad_bands))
cat(sprintf("Total clean bands remaining:       %s (%s%% of original hyperspectral cube)\n",
            length(wavelengths) - total_bad_bands, pct_retained))

# Now that we have identified them, let's remove the bad bands
# Spectral subsettings (i.e., dropping metadata flagged bad bands)

# Subset
clean_band_indices <- which(!is_bad_band)
hsi_clean <- hsi_base[[clean_band_indices]]

# Assign descriptive layer names using our metadata wavelengths
# This will add true wavelengths instead of arbitrary "Band_XYZ" text
names(hsi_clean) <- paste0("WL_", round(wavelengths[clean_band_indices], 1), "nm")

# Let's build a new plot
# Compute the mean profile of ONLY the remaining clean bands
hsi_clean_mean <- terra::global(hsi_clean, "mean", na.rm = TRUE)[, 1]

# But build a template vector matching the original 426
full_gap_profile <- rep(NA, length(wavelengths))

# Populate the clean indices back into their exact physical positions
full_gap_profile[!is_bad_band] <- hsi_clean_mean

# Plot
plot(wavelengths, full_gap_profile, type = "n",
     xlab = "Wavelength Center (nm)", ylab = "Mean Reflectance Value",
     main = "Cleaned Spectroscopy Baseline (Dropped Noise Gaps Visible)",
     xaxt = "n")
axis(1, at = seq(400, 2400, by = 200))

# Draw gray bounding boxes indicating exactly where the code dropped data blocks
if(nrow(bad_blocks) > 0) {
  for(i in 1:nrow(bad_blocks)) {
    rect(wavelengths[bad_blocks$Start[i]], -200, 
         wavelengths[bad_blocks$End[i]], max(hsi_mean_profile) + 500, 
         col = rgb(0.1, 0.1, 0.1, 0.05), border = "gray85", lty = "dashed")
  }
}

# Plot the signature lines. Because dropped indices are NA, R will natively 
# break the continuous line and leave clean visual holes!
lines(wavelengths, full_gap_profile, col = "darkgreen", lwd = 3)

legend("topright", legend = c("Clean bands", "Bad band area"),
       col = c("darkgreen", "gray85"), lwd = c(3, 1), 
       fill = c(NA, rgb(0.1, 0.1, 0.1, 0.05)), border = c(NA, "gray85"), bty = "n")


# Isolated band filter
# Define a minimum threshold: a group of clean bands must be at least 5 bands 
# wide to be considered a valid, continuous spectral segment
clean_rle <- rle(!is_bad_band)
min_continuous_bands <- 5
current_idx <- 1

for(i in 1:length(clean_rle$lengths)) {
  span_length <- clean_rle$lengths[i]
  is_clean_block <- clean_rle$values[i]
  
  # If it's a clean block, but shorter than our minimum threshold, mark it as bad
  if(is_clean_block && span_length < min_continuous_bands) {
    bad_indices_to_flag <- current_idx:(current_idx + span_length - 1)
    is_bad_band[bad_indices_to_flag] <- TRUE
    
    cat(sprintf("Dropped %s isolated band(s) starting near wavelength %s nm\n", 
                span_length, round(wavelengths[current_idx], 1)))
  }
  
  current_idx <- current_idx + span_length
}

# Update the summary metrics
remaining_clean_count <- sum(!is_bad_band)
cat(sprintf("Final polished stack contains %s valid continuous bands.\n", remaining_clean_count))

# And let's replot this again
polished_band_indices <- which(!is_bad_band)
hsi_clean_polished    <- hsi_base[[polished_band_indices]] 

# Compute the mean profile of only the remaining 325 bands
hsi_polished_mean <- terra::global(hsi_clean_polished, "mean", na.rm = TRUE)[, 1]

# Build a full-spectrum template vector matching your original channels
full_gap_profile <- rep(NA, length(wavelengths))

# Populate the clean indices back
full_gap_profile[polished_band_indices] <- hsi_polished_mean

# Version 2 cause I was getting a bug
hsi_full_mean_profile <- terra::global(hsi_base, "mean", na.rm = TRUE)[, 1]
hsi_polished_mean <- hsi_full_mean_profile[!is_bad_band]
full_gap_profile <- rep(NA, length(wavelengths))
full_gap_profile[!is_bad_band] <- hsi_polished_mean

# Plot
plot(wavelengths, full_gap_profile, type = "n",
     xlab = "Wavelength Center (nm)", ylab = "Mean Reflectance Value",
     main = "Final Cleaned Spectroscopy Baseline (Isolated Noise Removed)",
     xaxt = "n")
axis(1, at = seq(400, 2400, by = 200))

# Draw gray bounding boxes again
new_bad_rle    <- rle(is_bad_band)
new_end_idx    <- cumsum(new_bad_rle$lengths)
new_start_idx  <- c(1, new_end_idx[-length(new_end_idx)] + 1)
new_bad_blocks <- data.frame(Start = new_start_idx[new_bad_rle$values], End = new_end_idx[new_bad_rle$values])
if(nrow(new_bad_blocks) > 0) {
  for(i in 1:nrow(new_bad_blocks)) {
    rect(wavelengths[new_bad_blocks$Start[i]], -200, 
         wavelengths[new_bad_blocks$End[i]], max(hsi_mean_profile) + 500, 
         col = rgb(0.1, 0.1, 0.1, 0.05), border = "gray85", lty = "dashed")
  }
}

# Plot the signature 
lines(wavelengths, full_gap_profile, col = "darkgreen", lwd = 3)
legend("topright", legend = c("Good bands", "Bad bands"),
       col = c("darkgreen", "gray85"), lwd = c(3, 1), 
       fill = c(NA, rgb(0.1, 0.1, 0.1, 0.05)), border = c(NA, "gray85"), bty = "n")

# I know these data will still have problems though!

# Extract a spatial sample of our clean 325 bands to evaluate structures
set.seed(2026)
sample_pts_demo <- terra::spatSample(hsi_clean, size = 5000, method = "regular", as.points = TRUE)
vals_clean_demo <- terra::extract(hsi_clean, sample_pts_demo)[, -1]

# Compute the complete Pearson Correlation Matrix across the bands
corr_matrix <- cor(vals_clean_demo, use = "complete.obs")

# Calculate a localized band-to-band noise volatility metrics profile
# This computes how much adjacent bands deviate from a smooth spectral curve
band_volatility <- sapply(2:(ncol(vals_clean_demo)-1), function(b) {
  # Simple second-derivative proxy showing high-frequency band jitter
  mean(abs(vals_clean_demo[, b] - (vals_clean_demo[, b-1] + vals_clean_demo[, b+1])/2), na.rm=TRUE)
})

#plot
par(mfrow = c(1, 2), mar = c(4, 4, 4, 2))
# Correlation Heatmap demonstrating extreme information redundancy
image(1:ncol(corr_matrix), 1:ncol(corr_matrix), corr_matrix, 
      col = viridis::mako(100), axes = FALSE,
      xlab = "Clean Band Index", ylab = "Clean Band Index",
      main = "Band Correlation Heatmap")
axis(1); axis(2)
box()
# High-Frequency Volatility Curve showing underlying sensor jitter
plot(wavelengths[!is_bad_band][2:(ncol(vals_clean_demo)-1)], band_volatility, 
     type = "h", col = "firebrick", lwd = 1.5,
     xlab = "Wavelength Center (nm)", ylab = "Mean Local Jitter / Volatility",
     main = "Cross-Band Sensor Jitter (Noise))")
par(mfrow = c(1, 1))

# Need to denoise the data
# MNF: Minimum Noise Fraction

# Re-estimate noise structures
clean_band_indices <- which(!is_bad_band)
hsi_clean          <- hsi_base[[clean_band_indices]]
hsi_smoothed  <- terra::focal(hsi_clean, w = 3, fun = mean, na.rm = TRUE)
hsi_noise_est <- hsi_clean - hsi_smoothed

set.seed(2026)
sample_pts   <- terra::spatSample(hsi_clean, size = 15000, method = "regular", as.points = TRUE)
vals_signal  <- terra::extract(hsi_clean, sample_pts)[, -1]
vals_noise   <- terra::extract(hsi_noise_est, sample_pts)[, -1]

cov_signal <- cov(vals_signal, use = "complete.obs")
cov_noise  <- cov(vals_noise, use = "complete.obs")

# Solve the generalized eigenvalue problem
mnf_eigen    <- eigen(solve(cov_noise) %*% cov_signal)
mnf_loadings <- as.matrix(Re(mnf_eigen$vectors))
mnf_eigenvalues <- Re(mnf_eigen$values)

# Summarize
mnf_summary_card <- data.frame(
  Component = 1:10,
  Eigenvalue_SNR = round(mnf_eigenvalues[1:10], 2),
  Signal_Quality = sapply(mnf_eigenvalues[1:10], function(val) {
    if(val > 15) return("Excellent (High-Contrast Signal)")
    else if(val > 5) return("Good (Coherent Terrain Features)")
    else if(val > 1.5) return("Moderate (Transitioning to Noise Floor)")
    else return("Noise Floor (Discard Before Reconstruction)")
  })
)

#Report card
print(mnf_summary_card, row.names = FALSE)

suggested_cutoff <- max(which(mnf_eigenvalues > 1.5))
cat(sprintf("\n Out of %s bands, only the first %s components contain clean signal.\n", 
            terra::nlyr(hsi_clean), suggested_cutoff))

# Vectorizing forward MNF projections via matrix multiplication...because it is faster

# Extract only the loadings for the first 4 components we want to view
loadings_top4 <- mnf_loadings[, 1:4]

# Perform a single pass matrix transform
hsi_mnf_diagnostic_stack <- terra::app(hsi_clean, fun = function(x) {
  x %*% loadings_top4
})
names(hsi_mnf_diagnostic_stack) <- paste0("MNF_Component_", 1:4)

#Plot check
par(mfrow = c(2, 2), mar = c(1, 1, 3, 1))
plot(hsi_mnf_diagnostic_stack[[1]], main = "MNF Component 1", col = viridis::viridis(100), axes = FALSE)
plot(hsi_mnf_diagnostic_stack[[2]], main = "MNF Component 2", col = viridis::plasma(100), axes = FALSE)
plot(hsi_mnf_diagnostic_stack[[3]], main = "MNF Component 3", col = viridis::magma(100), axes = FALSE)
plot(hsi_mnf_diagnostic_stack[[4]], main = "MNF Component 4", col = viridis::inferno(100), axes = FALSE)
par(mfrow = c(1, 1)) 

# Re-projecting stack to generate 15 components

# Extract the loadings for the first 15 components
loadings_top15 <- mnf_loadings[, 1:15]

# Perform matrix transform (terra auto-allocates the 15 output layers)
hsi_mnf_diagnostic_stack <- terra::app(hsi_clean, 
                                       fun = function(x) { x %*% loadings_top15 })
names(hsi_mnf_diagnostic_stack) <- paste0("MNF_Component_", 1:15)

# Plotting function
par(mfrow = c(3, 5), mar = c(0.5, 0.5, 2, 0.5), oma = c(1, 1, 2, 1))
for(m in 1:15) {
  # Dynamically assign a color palette based on signal quality tiers
  if (m <= 3) {
    pal <- viridis::viridis(100)  # Excellent Signal (High Contrast)
  } else if (m <= 10) {
    pal <- viridis::plasma(100)   # Good Signal (Coherent Features)
  } else {
    pal <- viridis::inferno(100)  # Transitioning to Noise Floor
  }
  
  # Draw the layer panel safely using the updated stack
  plot(hsi_mnf_diagnostic_stack[[m]], 
       main = paste0("Component ", m), 
       col = pal, 
       axes = FALSE, 
       box = TRUE)
}
par(mfrow = c(1, 1)) 

# Re-running inverse MNF with no spatial blurring
# Project your forward scores safely using the vectorized app method
loadings_top10 <- mnf_loadings[, 1:10]
hsi_mnf_scores <- terra::app(hsi_clean, fun = function(x) { x %*% loadings_top10 })

# Extract values cleanly as a standard matrix (Pixels x 10)
mnf_matrix <- terra::values(hsi_mnf_scores, mat = TRUE)

# Take the exact matching slice of the Inverse Loadings Matrix (10 x 325)
inv_loadings_top10 <- solve(mnf_loadings)[1:10, ]

# Pure Vectorized Inverse Transform Multiplication
recon_matrix <- mnf_matrix %*% inv_loadings_top10

# Build your clean reconstructed SpatRaster output template
hsi_reconstructed <- hsi_clean
terra::values(hsi_reconstructed) <- recon_matrix
names(hsi_reconstructed) <- names(hsi_clean)

# This was giving me an error/warning, so retrying
# Define component cutoff
num_retained_components <- suggested_cutoff 

# Compute the Inverse Loadings Matrix
inv_loadings <- solve(mnf_loadings)

# Create a truncation matrix (keeps only the signal components)
# We copy the forward loadings but set columns beyond the cutoff to zero
truncated_loadings <- mnf_loadings
if (num_retained_components < ncol(truncated_loadings)) {
  truncated_loadings[, (num_retained_components + 1):ncol(truncated_loadings)] <- 0
}

# Collapse the entire Forward + Truncate + Inverse process into one matrix
# Matrix dimensions: (341 x 341) %*% (341 x 341) = (341 x 341)
comb_matrix <- truncated_loadings %*% inv_loadings

# Apply the transformation to the SpatRaster in one vectorized pass
# terra::app passes data chunks as matrices (rows = pixels, cols = bands)
hsi_reconstructed <- terra::app(hsi_clean, fun = function(x) {
  x %*% comb_matrix
})

# Restore the correct band names
names(hsi_reconstructed) <- names(hsi_clean)

# Plot to compare a random band before and after cleanup to verify artifact removal
target_band_to_check <- 100 # Change this index to inspect different regions

par(mfrow = c(1, 2), mar = c(2, 2, 3, 2))
plot(hsi_clean[[target_band_to_check]],
     main = paste("Original:", names(hsi_clean)[target_band_to_check]),
     col = viridis::cividis(100), axes = FALSE)

plot(hsi_reconstructed[[target_band_to_check]],
     main = paste("Denoised:", names(hsi_reconstructed)[target_band_to_check]),
     col = viridis::cividis(100), axes = FALSE)
par(mfrow = c(1, 1))

# RGB plot
visible_red_idx   <- which.min(abs(wavelengths[clean_band_indices] - 650))
visible_green_idx <- which.min(abs(wavelengths[clean_band_indices] - 550))
visible_blue_idx  <- which.min(abs(wavelengths[clean_band_indices] - 480))
rgb_indices       <- c(visible_red_idx, visible_green_idx, visible_blue_idx)

par(mfrow = c(1, 2), mar = c(2, 2, 3, 2))
# Original RGB
terra::plotRGB(hsi_clean, 
               r = rgb_indices[1], 
               g = rgb_indices[2], 
               b = rgb_indices[3], 
               stretch = "lin")

# Reconstructed RGB
terra::plotRGB(hsi_reconstructed, 
               r = rgb_indices[1], 
               g = rgb_indices[2], 
               b = rgb_indices[3], 
               stretch = "lin")
par(mfrow = c(1, 1))

# Striping more likely in the SWIR region

# Target SWIR bands prone to sensor line striping (around 1200nm, 1650nm, and 2200nm)
swir_red_idx   <- which.min(abs(wavelengths[clean_band_indices] - 1650))
swir_green_idx <- which.min(abs(wavelengths[clean_band_indices] - 1250))
swir_blue_idx  <- which.min(abs(wavelengths[clean_band_indices] - 2220))
swir_indices   <- c(swir_red_idx, swir_green_idx, swir_blue_idx)

par(mfrow = c(1, 2), mar = c(2, 2, 3, 2))

# Original SWIR
terra::plotRGB(hsi_clean, 
               r = swir_indices[1], g = swir_indices[2], b = swir_indices[3], 
               stretch = "lin")

# Denoised SWIR
terra::plotRGB(hsi_reconstructed, 
               r = swir_indices[1], g = swir_indices[2], b = swir_indices[3], 
               stretch = "lin")
par(mfrow = c(1, 1))

# Let's re-run our earlier check
# Extract matching spatial pixel samples from both datasets
set.seed(2026)
sample_pts_demo <- terra::spatSample(hsi_clean, size = 5000, method = "regular", as.points = TRUE)

vals_before <- terra::extract(hsi_clean, sample_pts_demo)[, -1]
vals_after  <- terra::extract(hsi_reconstructed, sample_pts_demo)[, -1]

# Calculate the local band-to-band jitter for BOTH cubes
jitter_before <- sapply(2:(ncol(vals_before)-1), function(b) {
  mean(abs(vals_before[, b] - (vals_before[, b-1] + vals_before[, b+1])/2), na.rm=TRUE)
})

jitter_after <- sapply(2:(ncol(vals_after)-1), function(b) {
  mean(abs(vals_after[, b] - (vals_after[, b-1] + vals_after[, b+1])/2), na.rm=TRUE)
})

# Get matching wavelengths vector for the x-axis
active_wavelengths <- wavelengths[!is_bad_band][2:(ncol(vals_before)-1)]

#Make a before-after plot
par(mfrow = c(1, 2), mar = c(4, 4, 4, 2))
plot(active_wavelengths, jitter_before, type = "h", col = "firebrick", lwd = 1.5,
     ylim = c(0, max(jitter_before) * 1.05),
     xlab = "Wavelength Center (nm)", ylab = "Mean Local Jitter / Volatility",
     main = "Before")
plot(active_wavelengths, jitter_after, type = "h", col = "forestgreen", lwd = 1.5,
     ylim = c(0, max(jitter_before) * 1.05),
     xlab = "Wavelength Center (nm)", ylab = "Mean Local Jitter / Volatility",
     main = "After")
par(mfrow = c(1, 1))

cat(sprintf("Maximum raw band jitter dropped from %s down to %s!\n", 
            round(max(jitter_before), 1), round(max(jitter_after), 1)))

# Band cleaning is an iterative process... clearly there are more bad bands
# Volatility-based secondary band filter
# Establish an empirical noise cutoff threshold based on your plot
# Looking at your graph, clean terrain trends sit well below 200
volatility_threshold <- 200

# Map the calculated volatility indices back to their true band names
# (Accounting for the 2-band offset required by the second-derivative calculation)
active_indices <- which(!is_bad_band)[2:(ncol(vals_before)-1)]

# Identify which bands breached the threshold
spiking_bands <- active_indices[band_volatility > volatility_threshold]

if(length(spiking_bands) > 0) {
  cat(sprintf("   • Secondary diagnostic caught %s residual atmospheric noise bands.\n", length(spiking_bands)))
  
  # Flag them as bad in your master logical array
  is_bad_band[spiking_bands] <- TRUE
  
  # Print the newly identified bad bands
  for(sb in spiking_bands) {
    cat(sprintf("     [Dropped] -> Band %s (%s nm) | Jitter: %s\n", 
                sb, round(wavelengths[sb], 1), round(band_volatility[which(active_indices == sb)], 1)))
  }
} else {
  cat("   • Secondary diagnostic complete: No additional bands breached the noise threshold.\n")
}

# Refresh your master clean stack to the newly polished layer count
clean_band_indices <- which(!is_bad_band)
hsi_clean <- hsi_base[[clean_band_indices]]
names(hsi_clean) <- paste0("WL_", round(wavelengths[clean_band_indices], 1), "nm")

# Next, re-aply filer for short segments (< 5 bands)
clean_rle <- rle(!is_bad_band)
min_continuous_bands <- 5
current_idx <- 1

for(i in 1:length(clean_rle$lengths)) {
  span_length <- clean_rle$lengths[i]
  is_clean_block <- clean_rle$values[i]
  
  if(is_clean_block && span_length < min_continuous_bands) {
    bad_indices_to_flag <- current_idx:(current_idx + span_length - 1)
    is_bad_band[bad_indices_to_flag] <- TRUE
    cat(sprintf("     [Pruned] -> Fragment of %s band(s) starting near %s nm\n", 
                span_length, round(wavelengths[current_idx], 1)))
  }
  current_idx <- current_idx + span_length
}

# Refresh raster stack
clean_band_indices <- which(!is_bad_band)
hsi_clean <- hsi_base[[clean_band_indices]]
names(hsi_clean) <- paste0("WL_", round(wavelengths[clean_band_indices], 1), "nm")
cat(sprintf("New stack contains %s bands.\n", terra::nlyr(hsi_clean)))

# Replot
# Mean profile values for only the remaining clean bands
hsi_polished_mean <- hsi_mean_profile[!is_bad_band]

# Build a full-spectrum template vector matching your original 426 bands
full_gap_profile <- rep(NA, length(wavelengths))

# Populate the clean indices back
full_gap_profile[!is_bad_band] <- hsi_polished_mean

# Plot
plot(wavelengths, full_gap_profile, type = "n",
     xlab = "Wavelength Center (nm)", ylab = "Mean Reflectance Value",
     main = "Cleaned profile",
     xaxt = "n")

axis(1, at = seq(400, 2400, by = 200))
grid(nx = NULL, ny = TRUE, col = "gray93", lty = "solid")

# Recompute the bad block boundaries for rendering the gray curtains
new_bad_rle    <- rle(is_bad_band)
new_end_idx    <- cumsum(new_bad_rle$lengths)
new_start_idx  <- c(1, new_end_idx[-length(new_end_idx)] + 1)
new_bad_blocks <- data.frame(Start = new_start_idx[new_bad_rle$values], End = new_end_idx[new_bad_rle$values])

if(nrow(new_bad_blocks) > 0) {
  for(i in 1:nrow(new_bad_blocks)) {
    rect(wavelengths[new_bad_blocks$Start[i]], -200, 
         wavelengths[new_bad_blocks$End[i]], max(hsi_mean_profile) + 500, 
         col = rgb(0.1, 0.1, 0.1, 0.05), border = "gray85", lty = "dashed")
  }
}

# Plot clean signature lines and points
lines(wavelengths, full_gap_profile, col = "darkgreen", lwd = 3)
points(wavelengths[!is_bad_band], hsi_polished_mean, col = "forestgreen", pch = 16, cex = 0.3)

legend("topright", legend = c("Polished Spectrum Segments", "Removed Noise / Window Gaps"),
       col = c("darkgreen", "gray85"), lwd = c(3, 1), 
       fill = c(NA, rgb(0.1, 0.1, 0.1, 0.05)), border = c(NA, "gray85"), bty = "n")

# MNF is one option, another could be PCA
# Pull values from the newly polished 325-band stack (Spikes are already gone)
hsi_matrix_polished <- terra::values(hsi_clean, mat = TRUE)

# Compute standard PCA rotation
pca_decomp <- princomp(hsi_matrix_polished, cor = FALSE, fix_sign = TRUE)

# Extract and truncate at the top 10 components
pca_loadings_top10 <- as.matrix(pca_decomp$loadings)[, 1:10]

# Vectorized Forward PCA Projection (Pixels x 10)
pca_scores_matrix <- hsi_matrix_polished %*% pca_loadings_top10

# Vectorized Inverse PCA Reconstruction (Pixels x 325)
recon_pca_matrix <- pca_scores_matrix %*% t(pca_loadings_top10)

# Add the band means back to undo the automatic mean centering
for(b in 1:ncol(recon_pca_matrix)) {
  recon_pca_matrix[, b] <- recon_pca_matrix[, b] + pca_decomp$center[b]
}

# Save into a clean SpatRaster template
hsi_reconstructed_pca <- hsi_clean
terra::values(hsi_reconstructed_pca) <- recon_pca_matrix
names(hsi_reconstructed_pca) <- names(hsi_clean)

# Plot RGB comparison
par(mfrow = c(1, 3), mar = c(2, 2, 3, 1))
terra::plotRGB(hsi_clean, 
               r = rgb_indices[1], g = rgb_indices[2], b = rgb_indices[3], 
               stretch = "lin", 
               main = "Original data")

terra::plotRGB(hsi_reconstructed, 
               r = rgb_indices[1], g = rgb_indices[2], b = rgb_indices[3], 
               stretch = "lin", 
               main = "MNF reconstructed data")

terra::plotRGB(hsi_reconstructed_pca, 
               r = rgb_indices[1], g = rgb_indices[2], b = rgb_indices[3], 
               stretch = "lin", 
               main = "PCA deconstructed data")
par(mfrow = c(1, 1))

# Same thing but for SWIR
par(mfrow = c(1, 3), mar = c(2, 2, 3, 1))
terra::plotRGB(hsi_clean, 
               r = swir_red_idx, g = swir_green_idx, b = swir_blue_idx, 
               stretch = "lin", 
               main = "Original")

terra::plotRGB(hsi_reconstructed, 
               r = swir_red_idx, g = swir_green_idx, b = swir_blue_idx, 
               stretch = "lin", 
               main = "MNF")

terra::plotRGB(hsi_reconstructed_pca, 
               r = swir_red_idx, g = swir_green_idx, b = swir_blue_idx, 
               stretch = "lin", 
               main = "PCA")

par(mfrow = c(1, 1))
# Thre is a lot of salt and pepper noise
# So, PCA is not good for dealing with noise
# But it is good at dimensionality reduction

# Hybrid workflow
# Pull current 325-band raster values into an in-memory matrix
hsi_matrix_polished <- terra::values(hsi_clean, mat = TRUE)

# Re-estimate noise and calculate fresh 325-band MNF loadings
hsi_smoothed  <- terra::focal(hsi_clean, w = 3, fun = mean, na.rm = TRUE)
hsi_noise_est <- hsi_clean - hsi_smoothed

set.seed(2026)
sample_pts   <- terra::spatSample(hsi_clean, size = 15000, method = "regular", as.points = TRUE)
vals_signal  <- terra::extract(hsi_clean, sample_pts)[, -1]
vals_noise   <- terra::extract(hsi_noise_est, sample_pts)[, -1]

cov_signal <- cov(vals_signal, use = "complete.obs")
cov_noise  <- cov(vals_noise, use = "complete.obs")

# Re-solve the eigenvalue problem for exactly 325 dimensions
mnf_eigen_fresh    <- eigen(solve(cov_noise) %*% cov_signal)
mnf_loadings_fresh <- as.matrix(Re(mnf_eigen_fresh$vectors))

# Stage 1: Forward MNF
# Extract the fresh loadings for the top 10 components
loadings_mnf_10 <- mnf_loadings_fresh[, 1:10]

# Linear algebra dimensions match perfectly now: [Pixels x 325] %*% [325 x 10]
mnf_scores_matrix <- hsi_matrix_polished %*% loadings_mnf_10

# Stage 2: standard PCA on clean MNF scores
hybrid_pca <- princomp(mnf_scores_matrix, cor = FALSE, fix_sign = TRUE)

# We compress the 10 MNF channels down into the top 3 PCA dimensions
hybrid_pca_cutoff <- 3
hybrid_pca_loadings <- as.matrix(hybrid_pca$loadings)[, 1:hybrid_pca_cutoff]

# Stage 3: hybrid reconstruction
# Project forward to the tight 3-dimensional hybrid space
hybrid_scores <- mnf_scores_matrix %*% hybrid_pca_loadings

# Run the inverse PCA step back to MNF space (10 dimensions)
recon_to_mnf_space <- hybrid_scores %*% t(hybrid_pca_loadings)
for(b in 1:ncol(recon_to_mnf_space)) {
  recon_to_mnf_space[, b] <- recon_to_mnf_space[, b] + hybrid_pca$center[b]
}

# Run the final inverse MNF step back to your 325 reflectance bands
inv_loadings_10 <- solve(mnf_loadings_fresh)[1:10, ]
final_hybrid_matrix <- recon_to_mnf_space %*% inv_loadings_10

# Save into your final SpatRaster layer template
hsi_hybrid_cleaned <- hsi_clean
terra::values(hsi_hybrid_cleaned) <- final_hybrid_matrix
names(hsi_hybrid_cleaned) <- names(hsi_clean)

#Plot
par(mfrow = c(1, 2), mar = c(2, 2, 3, 2))

terra::plotRGB(hsi_hybrid_cleaned, 
               r = rgb_indices[1], 
               g = rgb_indices[2], 
               b = rgb_indices[3], 
               stretch = "lin", 
               main = "Hyrbid RGB")

terra::plotRGB(hsi_hybrid_cleaned, 
               r = swir_red_idx, 
               g = swir_green_idx, 
               b = swir_blue_idx, 
               stretch = "lin", 
               main = "Hybrid SWIR")
par(mfrow = c(1, 1))

# Keeping MNF only
# Re-extract the current polished matrix values
hsi_matrix_polished <- terra::values(hsi_clean, mat = TRUE)

# Re-run a pure 10-component MNF inverse projection
mnf_cutoff <- 10
loadings_mnf_retained <- mnf_loadings_fresh[, 1:mnf_cutoff]
mnf_scores_pure <- hsi_matrix_polished %*% loadings_mnf_retained
recon_mnf_matrix_pure <- mnf_scores_pure %*% solve(mnf_loadings_fresh)[1:mnf_cutoff, ]

# Populate into its own unique raster object matching our layout name
hsi_reconstructed_mnf <- hsi_clean
terra::values(hsi_reconstructed_mnf) <- recon_mnf_matrix_pure
names(hsi_reconstructed_mnf) <- names(hsi_clean)
#We are going to move forward with the MNF only

# Alignment ####

# Wrap each object inside terra::rast() to safely convert old 'RasterLayer' classes
dataset_list <- list(
  "Hyperspectral (MNF)"   = terra::rast(hsi_reconstructed),
  "Multispectral (Smooth)" = terra::rast(ms_smooth_3x3),
  "LiDAR Terrain (DTM)"    = terra::rast(dtm_idw),
  "LiDAR Canopy (CHM)"     = terra::rast(chm_spikefree)
)

audit_records <- list()

for (name in names(dataset_list)) {
  layer <- dataset_list[[name]]
  
  # Safely extract resolution and round to 3 decimals
  res_val <- terra::res(layer)
  res_string <- paste0(round(res_val[1], 3), " x ", round(res_val[2], 3), " m")
  
  # Extract CRS string safely from the promoted SpatRaster class
  raw_crs <- as.character(terra::crs(layer))
  
  # Clean up the text string for neat table formatting
  if (is.null(raw_crs) || raw_crs == "") {
    crs_string <- "Unknown / Unassigned"
  } else if (nchar(raw_crs) > 40) {
    crs_string <- paste0(substr(raw_crs, 1, 37), "...")
  } else {
    crs_string <- raw_crs
  }
  
  # Compile bounding box tracking extent
  ext_val <- terra::ext(layer)
  ext_string <- paste0("X[", round(ext_val$xmin, 1), ",", round(ext_val$xmax, 1), 
                       "] Y[", round(ext_val$ymin, 1), ",", round(ext_val$ymax, 1), "]")
  
  # Save metrics row
  audit_records[[name]] <- data.frame(
    Dataset        = name,
    Layers         = terra::nlyr(layer),
    Resolution     = res_string,
    CRS_String     = crs_string,
    Spatial_Extent = ext_string,
    stringsAsFactors = FALSE
  )
}

# Bind into a scannable table matrix and print to console
spatial_audit_table <- do.call(rbind, audit_records)
print(spatial_audit_table, row.names = FALSE)

#Aggregation

# Clear the graphics device cache if needed to ensure a fresh, clean window layout
#while(!is.null(dev.list())) dev.off()

# Assign objects directly to preserve all underlying pixel values!
# ms_smooth_3x3 and hsi_reconstructed are already true SpatRasters.
ms_promoted  <- ms_smooth_3x3
hsi_promoted <- hsi_reconstructed

# Dynamically calculate the aggregation cell factor between sensors (0.1m to 1m -> factor of 10)
ms_res  <- terra::res(ms_promoted)[1]
hsi_res <- terra::res(hsi_promoted)[1]
agg_factor <- round(hsi_res / ms_res)

cat(sprintf("   • Finer Multi-Spectral resolution: %s m | Coarser Hyper-Spectral resolution: %s m\n", 
            round(ms_res, 3), round(hsi_res, 3)))
cat(sprintf("   • Collapsing a %s x %s cluster of sub-pixels into each single new cell.\n", 
            agg_factor, agg_factor))

# Execute multi-band spatial downsampling using optimized string tokens
cat("   • Executing multi-band spatial downsampling methods (Mean, Max, Min)...\n")
ms_agg_mean <- terra::aggregate(ms_promoted, fact = agg_factor, fun = "mean", na.rm = TRUE)
ms_agg_max  <- terra::aggregate(ms_promoted, fact = agg_factor, fun = "max",  na.rm = TRUE)
ms_agg_min  <- terra::aggregate(ms_promoted, fact = agg_factor, fun = "min",  na.rm = TRUE)

# Restore original layer names to the aggregated stacks
names(ms_agg_mean) <- names(ms_promoted)
names(ms_agg_max)  <- names(ms_promoted)
names(ms_agg_min)  <- names(ms_promoted)

#Plot
par(mfrow = c(2, 2), mar = c(3, 3, 3, 2), oma = c(1, 1, 1, 1))

# Raw/original
terra::plotRGB(ms_promoted, r = 1, g = 2, b = 3, stretch = "lin",
               main = paste0("Original Fine Resolution\n(Raw Data: ", round(ms_res, 2), "m)"))

# Mean Value Aggregation
terra::plotRGB(ms_agg_mean, r = 1, g = 2, b = 3, stretch = "lin",
               main = paste0("Downsampled via MEAN\n(Balanced Colors: ", round(hsi_res, 2), "m)"))

# Maximum Value Aggregation
terra::plotRGB(ms_agg_max, r = 1, g = 2, b = 3, stretch = "lin",
               main = paste0("Downsampled via MAXIMUM\n(Overexposed Highlights: ", round(hsi_res, 2), "m)"))

# Minimum Value Aggregation
terra::plotRGB(ms_agg_min, r = 1, g = 2, b = 3, stretch = "lin",
               main = paste0("D. Downsampled via MINIMUM\n(Shadow Widening: ", round(hsi_res, 2), "m)"))
par(mfrow = c(1, 1))

# Trial and error
# Define your macro target resolution
macro_target_res <- 10.0  

# Calculate the aggregation factor from your 1.0m dataset
# (10m / 1m = factor of 10)
current_res_1m    <- terra::res(ms_agg_mean)[1]
macro_agg_factor  <- round(macro_target_res / current_res_1m)

# Using 'mean' to get balanced, broad landscape values across the 10-meter footprint
ms_agg_10m <- terra::aggregate(ms_agg_mean, fact = macro_agg_factor, fun = "mean", na.rm = TRUE)

# Restore matching structural band names
names(ms_agg_10m) <- names(ms_promoted)


par(mfrow = c(1, 2), mar = c(3, 3, 3, 2), oma = c(1, 1, 1, 1))

# Plot the 1.0m
terra::plotRGB(ms_agg_mean, r = 1, g = 2, b = 3, stretch = "lin",
               main = paste0("High Resolution Grid\n(Sensor Baseline: ", round(current_res_1m, 1), "m)"))
# Plot the 10.0m 
terra::plotRGB(ms_agg_10m, r = 1, g = 2, b = 3, stretch = "lin",
               main = paste0("Macro Landscape Grid\n(Coarse Target: ", round(macro_target_res, 1), "m)"))
par(mfrow = c(1, 1))


# Execute multi-band spatial downsampling using alternative methods
ms_agg_median <- terra::aggregate(ms_promoted, fact = agg_factor, fun = "median", na.rm = TRUE)
ms_agg_mode   <- terra::aggregate(ms_promoted, fact = agg_factor, fun = "modal",  na.rm = TRUE)

# Restore original layer names 
names(ms_agg_median) <- names(ms_promoted)
names(ms_agg_mode)   <- names(ms_promoted)

# Plotting the alternatives
par(mfrow = c(1, 2), mar = c(3, 3, 3, 2))

# Median Value Aggregation
terra::plotRGB(ms_agg_median, r = 1, g = 2, b = 3, stretch = "lin",
               main = paste0("Downsampled via MEDIAN\n(Outlier Resistant: ", round(hsi_res, 2), "m)"))

# Modal Value Aggregation
terra::plotRGB(ms_agg_mode, r = 1, g = 2, b = 3, stretch = "lin",
               main = paste0("Downsampled via MODE\n(Most Frequent: ", round(hsi_res, 2), "m)"))

par(mfrow = c(1, 1))

# Alignment and harmonization (cross sensor resampling)

# Use your cleaned Mean Multispectral aggregation layer as your source, 
# and promote raw LiDAR raster products directly to clean terra handles
ms_source   <- ms_agg_mean
dtm_source  <- terra::rast(dtm_idw)
chm_source  <- terra::rast(chm_spikefree)
hsi_template <- hsi_reconstructed # Master structural geometry grid target

# Resample 
# Matching Cell Boundaries, Sizes, and Grids)
# Multispectral Alignment: Use Bilinear interpolation for smooth color matching
ms_harmonized  <- terra::resample(ms_source,  hsi_template, method = "bilinear")

# Lidar DTM Alignment: Use Bilinear interpolation for continuous terrain slopes
dtm_harmonized <- terra::resample(dtm_source, hsi_template, method = "bilinear")

# Lidar CHM Alignment: Use Bilinear or Near to hold maximum crown edge gaps
chm_harmonized <- terra::resample(chm_source, hsi_template, method = "bilinear")

# Assign clean structural naming strings to the newly generated objects
names(dtm_harmonized) <- "LiDAR_DTM_Elevation_m"
names(chm_harmonized) <- "LiDAR_CHM_Height_m"

# Report card
final_list <- list(
  "Master Template (HSI)"  = hsi_template,
  "Aligned Multispectral"   = ms_harmonized,
  "Aligned LiDAR Terrain"   = dtm_harmonized,
  "Aligned LiDAR Canopy"    = chm_harmonized
)

final_audit <- list()
for (name in names(final_list)) {
  layer <- final_list[[name]]
  res_val <- terra::res(layer)
  ext_val <- terra::ext(layer)
  
  final_audit[[name]] <- data.frame(
    Dataset    = name,
    Layers     = terra::nlyr(layer),
    Resolution = paste0(round(res_val[1],2), "x", round(res_val[2],2), "m"),
    Ext_Xmin   = round(ext_val$xmin, 1),
    Ext_Xmax   = round(ext_val$xmax, 1),
    Ext_Ymin   = round(ext_val$ymin, 1),
    Ext_Ymax   = round(ext_val$ymax, 1),
    Rows       = terra::nrow(layer),
    Cols       = terra::ncol(layer)
  )
}
print(do.call(rbind, final_audit), row.names = FALSE)

# Plot
#while(!is.null(dev.list())) dev.off()
par(mfrow = c(2, 2), mar = c(3, 3, 3, 2), oma = c(1, 1, 1, 1))

# Master Hyperspectral Reference Baseline (True-Color Visible RGB Split)
# Uses the target wavelengths (Red, Green, Blue indices) we isolated earlier
terra::plotRGB(hsi_template, r = visible_red_idx, g = visible_green_idx, b = visible_blue_idx, 
               stretch = "lin", axes = TRUE,
               main = "A. Reference Hyperspectral Grid (1.0m Template)\n[Cleaned True-Color RGB Channels]")

# Harmonized Multispectral
terra::plotRGB(ms_harmonized, r = 1, g = 2, b = 3, stretch = "lin", axes = TRUE,
               main = "B. Resampled Multispectral Stack (1.0m Grid)\n[Bilinear Pixel Resolution Matching]")

# Lidar DTM
terra::plot(dtm_harmonized, col = terrain.colors(100), axes = TRUE,
            main = "C. LiDAR Ground Terrain (1.0m Baseline DTM)\n[Under-Canopy Elevation Contours]")

# Lidar CHM
terra::plot(chm_harmonized, col = viridis::plasma(100), axes = TRUE,
            main = "D. LiDAR Vegetation Canopy (1.0m Clean CHM)\n[Isolated Height Multi-Band Layer]")

# Restore original graphic display configurations
par(mfrow = c(1, 1))

# Export
# Define and create the export directory safely relative to the project root
export_dir <- file.path(".", "rsdata", "day2_output")
if(!dir.exists(export_dir)) {
  dir.create(export_dir, recursive = TRUE)
  cat(sprintf("   • Output folder successfully initialized at: '%s'\n", export_dir))
}

# Compile a unified cross-sensor master data fusion cube
# This stacks your multispectral bands, terrain elevation, and vegetation heights together
master_fused_cube <- c(ms_harmonized, dtm_harmonized, chm_harmonized)

# Write everything
terra::writeRaster(hsi_template, 
                   filename = file.path(export_dir, "PREPROCESSED_HARV_HYPERSPECTRAL_2016.tif"), 
                   datatype = "FLT4S", overwrite = TRUE)

terra::writeRaster(ms_harmonized, 
                   filename = file.path(export_dir, "HARMONIZED_HARV_MULTISPECTRAL_2016.tif"), 
                   datatype = "INT2U", overwrite = TRUE)

terra::writeRaster(dtm_harmonized, 
                   filename = file.path(export_dir, "HARMONIZED_HARV_LIDAR_DTM_2016.tif"), 
                   datatype = "FLT4S", overwrite = TRUE)

terra::writeRaster(chm_harmonized, 
                   filename = file.path(export_dir, "HARMONIZED_HARV_LIDAR_CHM_2016.tif"), 
                   datatype = "FLT4S", overwrite = TRUE)

terra::writeRaster(master_fused_cube, 
                   filename = file.path(export_dir, "MASTER_FUSED_MULTI_SENSOR_CUBE_2016.tif"), 
                   datatype = "FLT4S", overwrite = TRUE)

