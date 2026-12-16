#Day 3: Nov 12

# Practice:
# Spectral feature extraction
# Structural feature extraction
# Land use landcover (LULC) change
# Visualization and interpretation of derived features

# Load libraries
library(terra)
library(lidR)
library(FSA)
library(sf)
library(spdep)
library(ggplot2)
library(dplyr)
library(patchwork)

# Get data
crop_dir   <- file.path(".", "rsdata", "crop")
output_dir <- file.path(".", "rsdata", "day2_output")

# Lidar
las_2016_raw <- lidR::readLAS(file.path(crop_dir, "CROP_NEON_HARV_lidar_2016.laz"))
las_2024_raw <- lidR::readLAS(file.path(crop_dir, "CROP_NEON_HARV_lidar_2024.laz"))

# Hyper- and multi-spectral
hsi_template <- terra::rast(file.path(output_dir, "PREPROCESSED_HARV_HYPERSPECTRAL_2016.tif"))
msi_template <- terra::rast(file.path(output_dir, "HARMONIZED_HARV_MULTISPECTRAL_2016.tif"))

# 1m reference grid template
hsi_res_template <- hsi_template[] * 0

# Spatial geometry and grid alignment check
terra::nlyr(msi_template) #MS layer count
paste(names(msi_template), collapse = ", ") #MS layer names
terra::same.crs(hsi_template, msi_template) # Same CRS?
terra::ext(hsi_template) == terra::ext(msi_template) # Same extent?
all(terra::res(hsi_template) == terra::res(msi_template))  # Same resolution?
paste(terra::res(hsi_template), collapse = "x") # And what is it?
terra::compareGeom(hsi_template, msi_template, stopOnError = FALSE) # Exact grid match?

# Extract RGB bands by wavelength (HS) and band name (MS)
# Parse numeric wavelengths from HS layer names (e.g., "Band_27_513.9nm" -> 513.9)
hsi_nm <- as.numeric(gsub(".*_([0-9.]+)(nm)?$", "\\1", names(hsi_template)))

get_hsi_nm <- function(target_nm) {
  idx <- which.min(abs(hsi_nm - target_nm))
  cat(sprintf("   • HSI Target %5.1f nm -> %s\n", target_nm, names(hsi_template)[idx]))
  return(hsi_template[[idx]])
}

hsi_blue  <- get_hsi_nm(480) # Picks shortest available wavelength
hsi_green <- get_hsi_nm(550)
hsi_red   <- get_hsi_nm(670)

# Get MS RGB bands dynamically by name
msi_names_low <- tolower(names(msi_template))
msi_red   <- if (any(grepl("red",   msi_names_low))) msi_template[[grep("red",   msi_names_low)]] else msi_template[]
msi_green <- if (any(grepl("green", msi_names_low))) msi_template[[grep("green", msi_names_low)]] else msi_template[]
msi_blue  <- if (any(grepl("blue",  msi_names_low))) msi_template[[grep("blue",  msi_names_low)]] else msi_template[]

# Stack R-G-B layers in Red, Green, Blue order for terra::plotRGB()
hsi_rgb <- c(hsi_red, hsi_green, hsi_blue)
msi_rgb <- c(msi_red, msi_green, msi_blue)
names(hsi_rgb) <- names(msi_rgb) <- c("Red", "Green", "Blue")


# Plot!
par(mfrow = c(1, 2), mar = c(2, 2, 3, 2))
terra::plotRGB(msi_rgb, r = 1, g = 2, b = 3, stretch = "lin", axes = FALSE,
               main = "Multispectral RGB Composite (2016)")
terra::plotRGB(hsi_rgb, r = 1, g = 2, b = 3, stretch = "lin", axes = FALSE,
               main = "Hyperspectral Target RGB Composite (2016)")
par(mfrow = c(1, 1))
# Looks like a rotation problem with the images

# Identify and fix orientation (need to flip the HS cube)
# First, check which orientation aligns HSI with MS
# We test Normal, Vertical Flip, Horizontal Flip, and Both Flips using Red-band correlation
msi_red_1m <- terra::resample(msi_red, hsi_red, method = "bilinear")

test_orientations <- list(
  "As-Is (Current)" = hsi_red,
  "Flip Vertical"   = terra::flip(hsi_red, direction = "vertical"),
  "Flip Horizontal" = terra::flip(hsi_red, direction = "horizontal"),
  "Flip Both (180)" = terra::flip(terra::flip(hsi_red, "vertical"), "horizontal")
)

for (orient_name in names(test_orientations)) {
  r_test <- test_orientations[[orient_name]]
  terra::ext(r_test) <- terra::ext(msi_red_1m) # Ensure identical extent for pixel pairing
  cor_val <- cor(terra::values(r_test), terra::values(msi_red_1m), use = "complete.obs")
  cat(sprintf("   • %-18s -> Pearson r = %.4f\n", orient_name, cor_val))
}
# Q: And the winner is?

# Flip it
hsi_template <- terra::flip(hsi_template, direction = "vertical")
# And re-run
# Parse numeric wavelengths from HSI layer names (e.g., "Band_27_513.9nm" -> 513.9)
hsi_nm <- as.numeric(gsub(".*_([0-9.]+)(nm)?$", "\\1", names(hsi_template)))

get_hsi_nm <- function(target_nm) {
  idx <- which.min(abs(hsi_nm - target_nm))
  cat(sprintf("   • HSI Target %5.1f nm -> %s\n", target_nm, names(hsi_template)[idx]))
  return(hsi_template[[idx]])
}

# Get bands
hsi_blue  <- get_hsi_nm(480) # Picks shortest available wavelength (e.g., 513.9 nm)
hsi_green <- get_hsi_nm(550)
hsi_red   <- get_hsi_nm(670)
msi_names_low <- tolower(names(msi_template))
msi_red   <- if (any(grepl("red",   msi_names_low))) msi_template[[grep("red",   msi_names_low)]] else msi_template[]
msi_green <- if (any(grepl("green", msi_names_low))) msi_template[[grep("green", msi_names_low)]] else msi_template[]
msi_blue  <- if (any(grepl("blue",  msi_names_low))) msi_template[[grep("blue",  msi_names_low)]] else msi_template[]

# Stack them
hsi_rgb <- c(hsi_red, hsi_green, hsi_blue)
msi_rgb <- c(msi_red, msi_green, msi_blue)
names(hsi_rgb) <- names(msi_rgb) <- c("Red", "Green", "Blue")


# And plot again
par(mfrow = c(1, 2), mar = c(2, 2, 3, 2))
terra::plotRGB(msi_rgb, r = 1, g = 2, b = 3, stretch = "lin", axes = FALSE,
               main = "Multispectral RGB Composite (2016)")
terra::plotRGB(hsi_rgb, r = 1, g = 2, b = 3, stretch = "lin", axes = FALSE,
               main = "Hyperspectral Target RGB Composite (2016)")
par(mfrow = c(1, 1))
# That looks better!

# We have not looks at histograms and PDFs yet, so let's do that
plot_band_pdf <- function(r_band, band_label, sensor_label, fill_col) {
  vals <- terra::values(r_band, mat = FALSE)
  vals <- vals[is.finite(vals)]
  
  # Plot histogram scaled to probability density (freq = FALSE)
  hist(vals, breaks = 50, freq = FALSE,
       col    = adjustcolor(fill_col, alpha.f = 0.45),
       border = "white",
       xlab   = "Reflectance Value",
       ylab   = "Probability Density",
       main   = sprintf("%s — %s Band", sensor_label, band_label))
  
  # Overlay smooth kernel Probability Density Function (PDF) curve
  dens <- density(vals)
  lines(dens, col = fill_col, lwd = 2.5)
  abline(v = median(vals), col = "gray25", lty = "dashed", lwd = 1.5)
}

#Plot
par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))
# Top Row: Multispectral Red, Green, Blue
plot_band_pdf(msi_red,   "Red",   "MSI", "firebrick")
plot_band_pdf(msi_green, "Green", "MSI", "forestgreen")
plot_band_pdf(msi_blue,  "Blue",  "MSI", "royalblue3")

# Bottom Row: Hyperspectral Target Red, Green, Blue
plot_band_pdf(hsi_red,   "Red",   "HSI", "firebrick")
plot_band_pdf(hsi_green, "Green", "HSI", "forestgreen")
plot_band_pdf(hsi_blue,  "Blue",  "HSI", "royalblue3")
par(mfrow = c(1, 1))
# Q: How do these compare?

# Compute VARI (Visible Atmospherically Resistant Index) and compare via scatterplot
# VARI = (Green - Red) / (Green + Red - Blue)
calc_clean_vari <- function(red_rast, green_rast, blue_rast) {
  r_c <- terra::clamp(red_rast,   lower = 0, upper = Inf)
  g_c <- terra::clamp(green_rast, lower = 0, upper = Inf)
  b_c <- terra::clamp(blue_rast,  lower = 0, upper = Inf)
  
  denom <- g_c + r_c - b_c
  vari  <- terra::ifel(abs(denom) < 1e-6, NA, (g_c - r_c) / denom)
  return(terra::clamp(vari, lower = -1, upper = 1))
}
vari_msi <- calc_clean_vari(msi_red, msi_green, msi_blue)
vari_hsi <- calc_clean_vari(hsi_red, hsi_green, hsi_blue)
names(vari_msi) <- "VARI_MSI"
names(vari_hsi) <- "VARI_HSI"

# Align only if compareGeom() returned FALSE
if (!terra::compareGeom(vari_hsi, vari_msi, stopOnError = FALSE)) {
  vari_msi <- terra::resample(vari_msi, vari_hsi, method = "bilinear")
}

# Extract paired pixel values for quantitative validation
vari_df <- as.data.frame(c(vari_msi, vari_hsi), na.rm = TRUE)

r_val    <- cor(vari_df$VARI_MSI, vari_df$VARI_HSI)
r2_val   <- r_val^2
rmse_val <- sqrt(mean((vari_df$VARI_MSI - vari_df$VARI_HSI)^2))
bias_val <- mean(vari_df$VARI_HSI - vari_df$VARI_MSI)

cat(sprintf("Pearson r:  %.4f (R² = %.4f)\n", r_val, r2_val))
cat(sprintf("RMSE:       %.4f\n", rmse_val))
cat(sprintf("Mean Bias:  %+.4f (HSI minus MSI)\n", bias_val))

# Subsample for faster rendering
set.seed(2026)
plot_idx <- if (nrow(vari_df) > 15000) sample(nrow(vari_df), 15000) else seq_len(nrow(vari_df))
vari_sub <- vari_df[plot_idx, ]

# And plot
vari_range <- range(c(vari_sub$VARI_MSI, vari_sub$VARI_HSI), na.rm = TRUE)
par(mfrow = c(1, 3), mar = c(4, 4, 3, 2))
plot(vari_msi, col = viridis::viridis(50), range = vari_range, axes = FALSE, main = "Multispectral VARI (2016)")
plot(vari_hsi, col = viridis::viridis(50), range = vari_range, axes = FALSE, main = "Hyperspectral VARI (2016)")
plot(vari_sub$VARI_MSI, vari_sub$VARI_HSI,
     pch  = 16, cex = 0.45,
     col  = adjustcolor("forestgreen", alpha.f = 0.25),
     xlim = vari_range, ylim = vari_range,
     xlab = "Multispectral VARI",
     ylab = "Hyperspectral VARI",
     main = sprintf("HSI vs. MSI VARI (R² = %.3f)", r2_val))
grid(col = "gray88", lty = "dotted")
abline(0, 1, col = "firebrick", lwd = 2, lty = "dashed") # 1:1 identity line
abline(lm(VARI_HSI ~ VARI_MSI, data = vari_df), col = "black", lwd = 2) # OLS regression line
legend("bottomleft",
       legend = c("1:1 Line", "OLS Fit", sprintf("RMSE = %.3f", rmse_val)),
       col    = c("firebrick", "black", NA),
       lty    = c("dashed", "solid", NA),
       lwd    = c(2, 2, NA),
       bg     = "white", cex = 0.8)
par(mfrow = c(1, 1))

# Let's see if we can improve this
# Lots of trial and error!
# Perform empirical quantile/histogram matching

# Function to match source raster distribution to target raster distribution
match_histogram_ecdf <- function(source_rast, target_rast) {
  src_vals <- terra::values(source_rast, mat = FALSE)
  tgt_vals <- terra::values(target_rast, mat = FALSE)
  tgt_clean <- tgt_vals[is.finite(tgt_vals) & tgt_vals >= 0]
  
  # Compute empirical cumulative probabilities (0 to 1) for every valid MSI pixel
  ecdf_fn <- ecdf(src_vals[is.finite(src_vals)])
  probs   <- ecdf_fn(src_vals)
  
  # Map those probabilities onto the target HSI reflectance quantiles
  matched_vals <- as.numeric(quantile(tgt_clean, probs = probs, na.rm = TRUE, names = FALSE))
  
  out_rast <- source_rast
  terra::values(out_rast) <- matched_vals
  return(out_rast)
}

# Match each MS band to its corresponding HS band distribution
msi_red_matched   <- match_histogram_ecdf(msi_red,   hsi_red)
msi_green_matched <- match_histogram_ecdf(msi_green, hsi_green)
msi_blue_matched  <- match_histogram_ecdf(msi_blue,  hsi_blue)

# Compute VARI from the histogram-matched bands
vari_msi_matched <- calc_clean_vari(msi_red_matched, msi_green_matched, msi_blue_matched)
names(vari_msi_matched) <- "VARI_MSI_Matched"

# Extract paired values for before-after comparison
comp_df <- as.data.frame(c(vari_msi, vari_msi_matched, vari_hsi), na.rm = TRUE)

r2_raw   <- cor(comp_df$VARI_MSI,         comp_df$VARI_HSI)^2
rmse_raw <- sqrt(mean((comp_df$VARI_MSI - comp_df$VARI_HSI)^2))
bias_raw <- mean(comp_df$VARI_HSI - comp_df$VARI_MSI)

r2_mat   <- cor(comp_df$VARI_MSI_Matched, comp_df$VARI_HSI)^2
rmse_mat <- sqrt(mean((comp_df$VARI_MSI_Matched - comp_df$VARI_HSI)^2))
bias_mat <- mean(comp_df$VARI_HSI - comp_df$VARI_MSI_Matched)

cat(sprintf("Raw MSI VARI     -> R² = %.4f | RMSE = %.4f | Bias = %+.4f\n", r2_raw, rmse_raw, bias_raw))
cat(sprintf("Matched MSI VARI -> R² = %.4f | RMSE = %.4f | Bias = %+.4f\n", r2_mat, rmse_mat, bias_mat))
# Q: What happened?

# Let's visualize what happened
set.seed(2026)
sub_idx <- if (nrow(comp_df) > 15000) sample(nrow(comp_df), 15000) else seq_len(nrow(comp_df))
comp_sub <- comp_df[sub_idx, ]
v_lim    <- range(c(comp_sub$VARI_MSI, comp_sub$VARI_MSI_Matched, comp_sub$VARI_HSI), na.rm = TRUE)

par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.5, 1.5))
# Old VARI scatterplot
plot(comp_sub$VARI_MSI, comp_sub$VARI_HSI,
     pch = 16, cex = 0.45, col = adjustcolor("firebrick", alpha.f = 0.25),
     xlim = v_lim, ylim = v_lim,
     xlab = "Raw Multispectral VARI (DN)", ylab = "Hyperspectral VARI (Reflectance)",
     main = sprintf("Before Matching (R² = %.3f, RMSE = %.3f)", r2_raw, rmse_raw))
grid(col = "gray88", lty = "dotted")
abline(0, 1, col = "black", lwd = 2, lty = "dashed")

# Histogram-matched VARI scatterplot
plot(comp_sub$VARI_MSI_Matched, comp_sub$VARI_HSI,
     pch = 16, cex = 0.45, col = adjustcolor("forestgreen", alpha.f = 0.25),
     xlim = v_lim, ylim = v_lim,
     xlab = "Histogram-Matched MSI VARI", ylab = "Hyperspectral VARI (Reflectance)",
     main = sprintf("After Matching (R² = %.3f, RMSE = %.3f)", r2_mat, rmse_mat))
grid(col = "gray88", lty = "dotted")
abline(0, 1, col = "black", lwd = 2, lty = "dashed")

par(mfrow = c(1, 1))
# This method stretches pixels into dense middle clusters and compresses tails
# Also, stretching each band independently scrambles the pixel-level differences between bands

# Let's move onto the lidar data ####

# Going to follow the same process as yesterday, but with fewer checks
# Reclassify ground
las_24_classified <- lidR::classify_ground(las_2024_raw, algorithm = lidR::csf())
# Generate DTM using IDW
dtm_24_idw <- lidR::grid_terrain(las_24_classified, res = 1, algorithm = lidR::knnidw(k = 10, p = 2))
# Quick plot check
plot(dtm_24_idw, col = terrain.colors(100), main = "2024 DTM")
# Normalize heights
las_24_normalized <- lidR::normalize_height(las_24_classified, dtm_24_idw)
# Outlier filtering
las_24_tagged <- lidR::classify_noise(las_24_normalized, lidR::ivf(res = 5, n = 3))
las_24_clean  <- lidR::filter_poi(las_24_tagged, Classification != LASNOISE, Z >= 0)
# Generate CHM using spike-free
chm_24_spikefree <- lidR::rasterize_canopy(las_24_clean, res = 0.5, algorithm = lidR::spikefree(1.5))
# Quick plot check
plot(chm_24_spikefree, col = lidR::height.colors(50), main = "2024 CHM")

# Quick re-run of 2016 workflow
las_16_classified <- lidR::classify_ground(las_2016_raw, algorithm = lidR::csf())
dtm_16_idw        <- lidR::grid_terrain(las_16_classified, res = 1, algorithm = lidR::knnidw(k = 10, p = 2))
las_16_normalized <- lidR::normalize_height(las_16_classified, dtm_16_idw)
las_16_tagged     <- lidR::classify_noise(las_16_normalized, lidR::ivf(res = 5, n = 3))
las_16_clean      <- lidR::filter_poi(las_16_tagged, Classification != LASNOISE, Z >= 0)
chm_16_spikefree  <- lidR::rasterize_canopy(las_16_clean, res = 0.5, algorithm = lidR::spikefree(1.5))
# Quick plot check
plot(dtm_16_idw, col = lidR::height.colors(50), main = "2016 DTM")
plot(chm_16_spikefree, col = lidR::height.colors(50), main = "2016 CHM")

# Calculate metrics
hsi_template <- terra::rast(file.path(output_dir, "PREPROCESSED_HARV_HYPERSPECTRAL_2016.tif"))
hsi_res_template <- hsi_template[[1]] * 0 # Clear 1m reference grid canvas

align_to_template <- function(metric_raster, template) {
  resampled <- terra::resample(metric_raster, template, method = "bilinear")
  terra::ext(resampled) <- terra::ext(template)
  terra::crs(resampled) <- terra::crs(template)
  return(resampled)
}

# Q: we are going to compute a series of pixel metrics
# What does this mean?
?pixel_metrics
# See also here https://r-lidar.github.io/lidRbook/metrics.html
# And here https://github.com/r-lidar/lidR/wiki/stdmetrics

# Maximum Canopy Height (m)
m_chm_16 <- align_to_template(lidR::rasterize_canopy(las_16_clean, res = 1, algorithm = lidR::p2r()), hsi_res_template)
m_chm_24 <- align_to_template(lidR::rasterize_canopy(las_24_clean, res = 1, algorithm = lidR::p2r()), hsi_res_template)

# Vertical Canopy Complexity / Roughness (SD of Z)
m_sd_16 <- align_to_template(lidR::pixel_metrics(las_16_clean, ~sd(Z), res = 1), hsi_res_template)
m_sd_24 <- align_to_template(lidR::pixel_metrics(las_24_clean, ~sd(Z), res = 1), hsi_res_template)

# Understory Penetration Return Density (%)
understory_calc <- function(z) { (sum(z >= 0.5 & z < 3.0) / length(z)) * 100 }
m_und_16 <- align_to_template(lidR::pixel_metrics(las_16_clean, ~understory_calc(Z), res = 1), hsi_res_template)
m_und_24 <- align_to_template(lidR::pixel_metrics(las_24_clean, ~understory_calc(Z), res = 1), hsi_res_template)
# Here I am defining the understory as a vertical height slice
# that ranges from 0.5 meters up to (but not including) 3.0 meters
# Q: Is that reasonable? What happens if you change this?

# Foliage Height Diversity (Normalized Shannon Entropy)
# Quantifies layer stratification complexity. High values = multi-layered old growth.
fhd_entropy_calc <- function(z) {
  z_clean <- z[z >= 0.5] # Focus only on above-ground structural elements
  if(length(z_clean) < 5) return(0)

  # Break the vertical profile into explicit 2-meter layers up to a 40m ceiling
  breaks <- seq(0.5, 40.5, by = 2)
  counts <- table(cut(z_clean, breaks = breaks))
  p <- counts / sum(counts)
  p <- p[p > 0] # Discard empty layers to prevent log(0) blowouts

  if(length(p) <= 1) return(0)
  entropy <- -sum(p * log(p))
  normalized_entropy <- entropy / log(length(p)) # Force scale bounds between 0 and 1
  return(normalized_entropy)
}
m_fhd_16 <- align_to_template(lidR::pixel_metrics(las_16_clean, ~fhd_entropy_calc(Z), res = 1), hsi_res_template)
m_fhd_24 <- align_to_template(lidR::pixel_metrics(las_24_clean, ~fhd_entropy_calc(Z), res = 1), hsi_res_template)

# Canopy Return Density / Cover Fraction (%) 
# Measures percentage of pulses intercepted by the upper crowns (NDVI alternate proxy)
canopy_cover_calc <- function(z) { (sum(z >= 3.0) / length(z)) * 100 }
m_cov_16 <- align_to_template(lidR::pixel_metrics(las_16_clean, ~canopy_cover_calc(Z), res = 1), hsi_res_template)
m_cov_24 <- align_to_template(lidR::pixel_metrics(las_24_clean, ~canopy_cover_calc(Z), res = 1), hsi_res_template)

# Return Intensity (Mean Backscatter Magnitude)
# Targets structure density and wood/foliage material properties
m_int_16 <- align_to_template(lidR::pixel_metrics(las_16_clean, ~mean(Intensity), res = 1), hsi_res_template)
m_int_24 <- align_to_template(lidR::pixel_metrics(las_24_clean, ~mean(Intensity), res = 1), hsi_res_template)

# Above ground biomass estimate
# Standard Area-Based Approach (ABA) allometric power-law proxy using 
# mean canopy height (H_mean) and canopy cover fraction (CC)
# Note: You can and should adjust coefficients (a, b, c) using field data when available!
agb_proxy_calc <- function(z) {
  z_veg <- z[z >= 0.5]
  if (length(z_veg) < 5) return(0)
  
  h_mean <- mean(z_veg)
  cc     <- sum(z >= 3.0) / length(z) # Cover fraction (0 to 1)
  
  # Generic temperate/boreal power-law form: AGB = a * (H_mean^b) * (CC^c)
  agb <- 12.5 * (h_mean ^ 1.35) * (cc ^ 0.65)
  return(agb)
}
m_agb_16 <- align_to_template(lidR::pixel_metrics(las_16_clean, ~agb_proxy_calc(Z), res = 1), hsi_res_template)
m_agb_24 <- align_to_template(lidR::pixel_metrics(las_24_clean, ~agb_proxy_calc(Z), res = 1), hsi_res_template)


# Compute differenced products
delta_height    <- m_chm_24 - m_chm_16
delta_roughness <- m_sd_24  - m_sd_16
delta_density   <- m_und_24 - m_und_16
delta_fhd       <- m_fhd_24 - m_fhd_16
delta_cover     <- m_cov_24 - m_cov_16
delta_intensity <- m_int_24 - m_int_16
delta_agb       <- m_agb_24 - m_agb_16

# And plot them!
diff_palette <- colorRampPalette(c("firebrick", "gray96", "dodgerblue4"))(100)

# Helper function to keep all 7 three-panel dashboards clean and consistent
plot_metric_triptych <- function(r16, r24, r_diff, base_pal, titles) {
  # Center the difference color scale around 0 so white/gray always means "no change"
  max_abs <- max(abs(terra::minmax(r_diff)), na.rm = TRUE)
  if (max_abs == 0 || is.infinite(max_abs)) max_abs <- 1
  diff_breaks <- seq(-max_abs, max_abs, length.out = 101)
  
  par(mfrow = c(1, 3), mar = c(2, 2, 3, 2))
  plot(r16,    col = base_pal,     axes = FALSE, main = titles[1])
  plot(r24,    col = base_pal,     axes = FALSE, main = titles[2])
  plot(r_diff, col = diff_palette, axes = FALSE, main = titles[3], range = c(-max_abs, max_abs))
  par(mfrow = c(1, 1))
}

plot_metric_triptych(
  m_chm_16, m_chm_24, delta_height,
  viridis::viridis(50),
  c("Max Height: 2016 (m)", "Max Height: 2024 (m)", "Delta Canopy Height (m)")
)

plot_metric_triptych(
  m_sd_16, m_sd_24, delta_roughness,
  viridis::plasma(50),
  c("SD: 2016", "SD: 2024", "Delta Vertical SD")
)

plot_metric_triptych(
  m_und_16, m_und_24, delta_density,
  viridis::cividis(50),
  c("Understory: 2016 (%)", "Understory: 2024 (%)", "Delta Understory Density (%)")
)

plot_metric_triptych(
  m_fhd_16, m_fhd_24, delta_fhd,
  viridis::magma(50),
  c("FHD 2016", "FHD 2024", "Delta FHD")
)

plot_metric_triptych(
  m_cov_16, m_cov_24, delta_cover,
  colorRampPalette(c("beige", "darkgreen"))(50),
  c("Canopy Cover: 2016 (%)", "Canopy Cover: 2024 (%)", "Delta Cover Fraction (%)")
)

plot_metric_triptych(
  m_int_16, m_int_24, delta_intensity,
  gray.colors(50),
  c("Intensity: 2016 Base", "Intensity: 2024 Base", "Delta Return Intensity")
)
# There is a miscalibration of the intensity values, look at th scales
# Let's normalize the years using min-max scaling when we are done plotting

plot_metric_triptych(
  m_agb_16, m_agb_24, delta_agb,
  viridis::mako(50),
  c("AGB Proxy: 2016 (Mg/ha)", "AGB Proxy: 2024 (Mg/ha)", "Delta Biomass (Mg/ha)")
)

# Standardizing intensity metrics to a shared scale
# Compute raw mean intensities as before
m_int_16_raw <- align_to_template(lidR::pixel_metrics(las_16_clean, ~mean(Intensity), res = 1), hsi_res_template)
m_int_24_raw <- align_to_template(lidR::pixel_metrics(las_24_clean, ~mean(Intensity), res = 1), hsi_res_template)

# Implement Min-Max scaling function to force values between 0 and 1 safely
normalize_raster <- function(rast_obj) {
  min_val <- terra::global(rast_obj, "min", na.rm = TRUE)[1, 1]
  max_val <- terra::global(rast_obj, "max", na.rm = TRUE)[1, 1]
  return((rast_obj - min_val) / (max_val - min_val))
}

m_int_16 <- normalize_raster(m_int_16_raw)
m_int_24 <- normalize_raster(m_int_24_raw)

# Compute the corrected difference product using identical scales
delta_intensity <- m_int_24 - m_int_16

#Plot
par(mfrow = c(1, 3), mar = c(2, 2, 3, 4))
diff_palette <- colorRampPalette(c("firebrick", "gray96", "dodgerblue4"))(100)

plot(m_int_16,       col = gray.colors(50), axes = FALSE, main = "Normalized Intensity: 2016", range = c(0, 1))
plot(m_int_24,       col = gray.colors(50), axes = FALSE, main = "Normalized Intensity: 2024", range = c(0, 1))
plot(delta_intensity, col = diff_palette,    axes = FALSE, main = "True Delta Return Intensity")
par(mfrow = c(1, 1))

# There is also a bigger issue of an artifact
# We are going to plot point density (points per m²) to see the flightline seam directly
dens_16 <- lidR::rasterize_density(las_16_clean, res = 1)
plot(dens_16, main = "2016 Pulse Density (pts/m²)")

# Check flightline IDs (PointSourceID)
table(las_16_clean$PointSourceID)

# Remove overlap seam and homogeneize point density
# Remove points flagged as flightline overlap (LAS standard flag) if present
if ("Overlap_flag" %in% names(las_16_clean@data)) {
  las_16_clean <- lidR::filter_poi(las_16_clean, Overlap_flag == FALSE)
}
if ("Overlap_flag" %in% names(las_24_clean@data)) {
  las_24_clean <- lidR::filter_poi(las_24_clean, Overlap_flag == FALSE)
}

# Trim extreme off-nadir scan angles (reduces intensity & penetration bias at strip edges)
if ("ScanAngleRank" %in% names(las_16_clean@data)) {
  las_16_clean <- lidR::filter_poi(las_16_clean, abs(ScanAngleRank) <= 15)
}
if ("ScanAngleRank" %in% names(las_24_clean@data)) {
  las_24_clean <- lidR::filter_poi(las_24_clean, abs(ScanAngleRank) <= 15)
}

# Homogenize pulse density across space and time (e.g., 4 pulses/m² over 2m cells)
las_16_bal <- lidR::decimate_points(las_16_clean, lidR::homogenize(density = 4, res = 2, use_pulse = TRUE))
las_24_bal <- lidR::decimate_points(las_24_clean, lidR::homogenize(density = 4, res = 2, use_pulse = TRUE))

# Warning message, so we are going to retrieve pulses to be save
# Check if valid gpstime exists to reconstruct individual laser pulses
if ("gpstime" %in% names(las_16_clean@data) && length(unique(las_16_clean$gpstime)) > 1) {
  las_16_clean <- lidR::retrieve_pulses(las_16_clean)
  las_24_clean <- lidR::retrieve_pulses(las_24_clean)
  
  las_16_bal <- lidR::decimate_points(las_16_clean, lidR::homogenize(density = 4, res = 2, use_pulse = TRUE))
  las_24_bal <- lidR::decimate_points(las_24_clean, lidR::homogenize(density = 4, res = 2, use_pulse = TRUE))
} else {
  # Fallback if gpstime was stripped from the LAS file: decimate by points
  message("No valid gpstime found; falling back to point-based homogenization.")
  las_16_bal <- lidR::decimate_points(las_16_clean, lidR::homogenize(density = 4, res = 2, use_pulse = FALSE))
  las_24_bal <- lidR::decimate_points(las_24_clean, lidR::homogenize(density = 4, res = 2, use_pulse = FALSE))
}

# Before-after check
dens_16_raw <- lidR::rasterize_density(lidR::filter_first(las_16_clean), res = 1)
dens_16_bal <- lidR::rasterize_density(lidR::filter_first(las_16_bal),   res = 1)

dens_24_raw <- lidR::rasterize_density(lidR::filter_first(las_24_clean), res = 1)
dens_24_bal <- lidR::rasterize_density(lidR::filter_first(las_24_bal),   res = 1)

# Plot 1x4 side-by-side comparison with a fixed color scale (0 to 15 pulses/m²)
par(mfrow = c(1, 4), mar = c(2, 1, 3, 3))
plot(dens_16_raw[[1]], col = viridis::viridis(50), range = c(0, 15), axes = FALSE, main = "2016 Raw")
plot(dens_16_bal[[1]], col = viridis::viridis(50), range = c(0, 15), axes = FALSE, main = "2016 Balanced")
plot(dens_24_raw[[1]], col = viridis::viridis(50), range = c(0, 15), axes = FALSE, main = "2024 Raw")
plot(dens_24_bal[[1]], col = viridis::viridis(50), range = c(0, 15), axes = FALSE, main = "2024 Balanced")
par(mfrow = c(1, 1))

# Print summary statistics to console
cat("2016 Raw Median:     ", round(median(terra::values(dens_16_raw), na.rm = TRUE), 2), "\n")
cat("2016 Balanced Median:", round(median(terra::values(dens_16_bal), na.rm = TRUE), 2), "\n")
cat("2024 Raw Median:     ", round(median(terra::values(dens_24_raw), na.rm = TRUE), 2), "\n")
cat("2024 Balanced Median:", round(median(terra::values(dens_24_bal), na.rm = TRUE), 2), "\n")

# Recompute metrics and plot
align_to_template <- function(metric_raster, template) {
  resampled <- terra::resample(metric_raster, template, method = "bilinear")
  terra::ext(resampled) <- terra::ext(template)
  terra::crs(resampled) <- terra::crs(template)
  return(resampled)
}
m_chm_16 <- align_to_template(lidR::rasterize_canopy(las_16_bal, res = 1, algorithm = lidR::p2r()), hsi_res_template)
m_chm_24 <- align_to_template(lidR::rasterize_canopy(las_24_bal, res = 1, algorithm = lidR::p2r()), hsi_res_template)
m_sd_16 <- align_to_template(lidR::pixel_metrics(las_16_bal, ~sd(Z), res = 1), hsi_res_template)
m_sd_24 <- align_to_template(lidR::pixel_metrics(las_24_bal, ~sd(Z), res = 1), hsi_res_template)
understory_calc <- function(z) {
  if (length(z) < 3) return(NA_real_)
  (sum(z >= 0.5 & z < 3.0) / length(z)) * 100
}
m_und_16 <- align_to_template(lidR::pixel_metrics(las_16_bal, ~understory_calc(Z), res = 1), hsi_res_template)
m_und_24 <- align_to_template(lidR::pixel_metrics(las_24_bal, ~understory_calc(Z), res = 1), hsi_res_template)
fhd_entropy_calc <- function(z) {
  z_clean <- z[z >= 0.5]
  if (length(z_clean) < 3) return(NA_real_)
  
  breaks <- seq(0.5, 40.5, by = 2)
  counts <- table(cut(z_clean, breaks = breaks))
  p <- counts / sum(counts)
  p <- p[p > 0]
  
  if (length(p) <= 1) return(0)
  entropy <- -sum(p * log(p))
  return(entropy / log(length(p)))
}
m_fhd_16 <- align_to_template(lidR::pixel_metrics(las_16_bal, ~fhd_entropy_calc(Z), res = 1), hsi_res_template)
m_fhd_24 <- align_to_template(lidR::pixel_metrics(las_24_bal, ~fhd_entropy_calc(Z), res = 1), hsi_res_template)
canopy_cover_calc <- function(z) {
  if (length(z) < 3) return(NA_real_)
  (sum(z >= 3.0) / length(z)) * 100
}
m_cov_16 <- align_to_template(lidR::pixel_metrics(las_16_bal, ~canopy_cover_calc(Z), res = 1), hsi_res_template)
m_cov_24 <- align_to_template(lidR::pixel_metrics(las_24_bal, ~canopy_cover_calc(Z), res = 1), hsi_res_template)
m_int_16 <- align_to_template(lidR::pixel_metrics(las_16_bal, ~mean(Intensity), res = 1), hsi_res_template)
m_int_24 <- align_to_template(lidR::pixel_metrics(las_24_bal, ~mean(Intensity), res = 1), hsi_res_template)
agb_proxy_calc <- function(z) {
  if (length(z) < 3) return(NA_real_)
  z_veg <- z[z >= 0.5]
  if (length(z_veg) == 0) return(0)
  
  h_mean <- mean(z_veg)
  cc     <- sum(z >= 3.0) / length(z)
  return(12.5 * (h_mean ^ 1.35) * (cc ^ 0.65))
}
m_agb_16 <- align_to_template(lidR::pixel_metrics(las_16_bal, ~agb_proxy_calc(Z), res = 1), hsi_res_template)
m_agb_24 <- align_to_template(lidR::pixel_metrics(las_24_bal, ~agb_proxy_calc(Z), res = 1), hsi_res_template)

# Differenced products
delta_height    <- m_chm_24 - m_chm_16
delta_roughness <- m_sd_24  - m_sd_16
delta_density   <- m_und_24 - m_und_16
delta_fhd       <- m_fhd_24 - m_fhd_16
delta_cover     <- m_cov_24 - m_cov_16
delta_intensity <- m_int_24 - m_int_16
delta_agb       <- m_agb_24 - m_agb_16

# Visualize
diff_palette <- colorRampPalette(c("firebrick", "gray96", "dodgerblue4"))(100)

plot_metric_triptych <- function(r16, r24, r_diff, base_pal, titles) {
  # Share identical color range across 2016 and 2024 base maps
  base_min <- min(c(terra::minmax(r16), terra::minmax(r24)), na.rm = TRUE)
  base_max <- max(c(terra::minmax(r16), terra::minmax(r24)), na.rm = TRUE)
  if (is.infinite(base_min) || is.infinite(base_max) || base_min == base_max) {
    base_min <- 0; base_max <- 1
  }
  
  # Center difference scale around 0 (neutral gray = no change)
  max_abs <- max(abs(terra::minmax(r_diff)), na.rm = TRUE)
  if (max_abs == 0 || is.infinite(max_abs)) max_abs <- 1
  
  par(mfrow = c(1, 3), mar = c(2, 2, 3, 2))
  plot(r16,    col = base_pal,     axes = FALSE, main = titles[1], range = c(base_min, base_max))
  plot(r24,    col = base_pal,     axes = FALSE, main = titles[2], range = c(base_min, base_max))
  plot(r_diff, col = diff_palette, axes = FALSE, main = titles[3], range = c(-max_abs, max_abs))
  par(mfrow = c(1, 1))
}


plot_metric_triptych(
  m_chm_16, m_chm_24, delta_height,
  viridis::viridis(50),
  c("Max Height: 2016 (m)", "Max Height: 2024 (m)", "Delta Canopy Height (m)")
)

plot_metric_triptych(
  m_sd_16, m_sd_24, delta_roughness,
  viridis::plasma(50),
  c("SD: 2016", "SD: 2024", "Delta Vertical SD")
)

plot_metric_triptych(
  m_und_16, m_und_24, delta_density,
  viridis::cividis(50),
  c("Understory: 2016 (%)", "Understory: 2024 (%)", "Delta Understory Density (%)")
)

plot_metric_triptych(
  m_fhd_16, m_fhd_24, delta_fhd,
  viridis::magma(50),
  c("FHD 2016", "FHD 2024", "Delta FHD")
)

plot_metric_triptych(
  m_cov_16, m_cov_24, delta_cover,
  colorRampPalette(c("beige", "darkgreen"))(50),
  c("Canopy Cover: 2016 (%)", "Canopy Cover: 2024 (%)", "Delta Cover Fraction (%)")
)

plot_metric_triptych(
  m_int_16, m_int_24, delta_intensity,
  gray.colors(50),
  c("Intensity: 2016 Base", "Intensity: 2024 Base", "Delta Return Intensity")
)

plot_metric_triptych(
  m_agb_16, m_agb_24, delta_agb,
  viridis::mako(50),
  c("AGB Proxy: 2016 (Mg/ha)", "AGB Proxy: 2024 (Mg/ha)", "Delta Biomass (Mg/ha)")
)

# Alternate visualization as a cross section
plot_profile_triptych <- function(r16, r24, r_diff, base_pal, titles, y_label) {
  # Extract coordinates (x, y) and metric values for all valid pixels
  df16   <- terra::as.data.frame(r16,    xy = TRUE, na.rm = TRUE)
  df24   <- terra::as.data.frame(r24,    xy = TRUE, na.rm = TRUE)
  dfdiff <- terra::as.data.frame(r_diff, xy = TRUE, na.rm = TRUE)
  
  names(df16)[3]   <- "val"
  names(df24)[3]   <- "val"
  names(dfdiff)[3] <- "val"
  
  # Share identical vertical scale (Y-axis) and color scale across 2016 and 2024
  y_lim <- range(c(df16$val, df24$val), na.rm = TRUE)
  
  # Map values to color palettes
  col16   <- base_pal[cut(df16$val, breaks = seq(y_lim[1], y_lim[2], length.out = length(base_pal) + 1), include.lowest = TRUE)]
  col24   <- base_pal[cut(df24$val, breaks = seq(y_lim[1], y_lim[2], length.out = length(base_pal) + 1), include.lowest = TRUE)]
  
  max_abs <- max(abs(dfdiff$val), na.rm = TRUE)
  if (max_abs == 0 || is.infinite(max_abs)) max_abs <- 1
  coldiff <- diff_palette[cut(dfdiff$val, breaks = seq(-max_abs, max_abs, length.out = length(diff_palette) + 1), include.lowest = TRUE)]
  
  # Render 3-panel cross-section profile
  par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
  
  plot(df16$x, df16$val, col = col16, pch = 1, cex = 0.7,
       ylim = y_lim, xlab = "Easting (m)", ylab = y_label, main = titles[1])
  grid(col = "gray88", lty = "dotted")
  
  plot(df24$x, df24$val, col = col24, pch = 1, cex = 0.7,
       ylim = y_lim, xlab = "Easting (m)", ylab = y_label, main = titles[2])
  grid(col = "gray88", lty = "dotted")
  
  plot(dfdiff$x, dfdiff$val, col = coldiff, pch = 1, cex = 0.7,
       ylim = c(-max_abs, max_abs), xlab = "Easting (m)", ylab = paste("Delta", y_label), main = titles[3])
  abline(h = 0, col = "gray40", lwd = 1.5, lty = "dashed") # Zero-change reference line
  grid(col = "gray88", lty = "dotted")
  
  par(mfrow = c(1, 1))
}

# Example: Render Cross-Section Profile for Canopy Height
plot_profile_triptych(
  m_chm_16, m_chm_24, delta_height,
  viridis::viridis(50),
  c("Canopy Profile: 2016 (m)", "Canopy Profile: 2024 (m)", "Delta Height Profile (m)"),
  y_label = "Canopy Height (m)"
)

# These differences plots are great, but we also need to think about scale and scale-dependency
# https://doi.org/10.1111/2041-210X.14040 

# Scale-dependency assessment
safe_metrics_wrapper <- function(Z, ReturnNumber, Intensity, Classification) {
  if (length(Z) < 5) {
    return(list(iqr=NA_real_, vci=NA_real_, entropy=NA_real_, fhd=NA_real_, vdr=NA_real_, top_rug=NA_real_,
                meanht=NA_real_, medht=NA_real_, moch=NA_real_, cc=NA_real_, crr=NA_real_,
                p5=NA_real_, p10=NA_real_, p25=NA_real_, p50=NA_real_, p75=NA_real_, p90=NA_real_, p95=NA_real_, p99=NA_real_))
  }
  
  first  <- ReturnNumber == 1L
  zfirst <- Z[first]
  nz     <- length(Z)
  
  top_rug_val <- if(length(zfirst) > 1) sd(zfirst) else 0.0
  vci_val     <- tryCatch(VCI(Z, zmax = max(Z)), error = function(e) NA_real_)
  ent_val     <- tryCatch(entropy(Z, zmax = max(Z)), error = function(e) NA_real_)
  
  metrics = list(
    iqr     = IQR(Z), 
    vci     = vci_val, 
    entropy = ent_val,
    fhd     = if(!is.na(ent_val)) (ent_val * log(max(Z))) else NA_real_,  
    vdr     = ((max(Z) - median(Z)) / max(Z)),
    top_rug = top_rug_val,
    meanht  = mean(Z),
    medht   = median(Z),
    moch    = if(length(zfirst) > 0) mean(zfirst) else NA_real_,
    cc      = 100.0 - ((sum(Classification < 2) / nz) * 100.0), 
    crr     = if((max(Z) - min(Z)) > 0) (mean(Z) - min(Z)) / (max(Z) - min(Z)) else 0.0,
    p5      = quantile(Z, probs = 0.05, names = FALSE),
    p10     = quantile(Z, probs = 0.10, names = FALSE),
    p25     = quantile(Z, probs = 0.25, names = FALSE),
    p50     = quantile(Z, probs = 0.50, names = FALSE),
    p75     = quantile(Z, probs = 0.75, names = FALSE),
    p90     = quantile(Z, probs = 0.90, names = FALSE),
    p95     = quantile(Z, probs = 0.95, names = FALSE),
    p99     = quantile(Z, probs = 0.99, names = FALSE)
  )
  return(metrics)
}

# We are going to test 1m, 5, 10m
target_scales      <- c(1, 5, 10)
scale_records      <- list()
raw_scale_data     <- list()
scale_rasters_list <- list()

for (scale in target_scales) {
  cat(sprintf("   • Calculating multi-attribute matrix layer at resolution: %sm...\n", scale))
  
  scale_rast <- lidR::pixel_metrics(
    las_24_clean, 
    ~safe_metrics_wrapper(Z, ReturnNumber, Intensity, Classification), 
    res = scale
  )
  
  if (!inherits(scale_rast, "SpatRaster")) {
    scale_rast <- terra::rast(scale_rast)
  }
  
  # Store each scale's raster so both the plots and Module 8.5 can use them
  scale_rasters_list[[paste0(scale, "m")]] <- scale_rast
  
  # Extract raw pixels for Kruskal-Wallis / Dunn tests
  raw_pixels <- as.data.frame(scale_rast, na.rm = TRUE)
  raw_pixels$Scale <- paste0(scale, "m")
  raw_scale_data[[length(raw_scale_data) + 1]] <- raw_pixels
  
  # Compile global summary stats
  mean_vals    <- terra::global(scale_rast, "mean", na.rm = TRUE)[, 1]
  sd_vals      <- terra::global(scale_rast, "sd", na.rm = TRUE)[, 1]
  metric_names <- names(scale_rast)
  
  for (m in seq_along(metric_names)) {
    scale_records[[length(scale_records) + 1]] <- data.frame(
      Scale       = paste0(scale, "m"),
      Metric      = metric_names[m],
      Global_Mean = round(mean_vals[m], 3),
      Global_SD   = round(sd_vals[m], 3),
      stringsAsFactors = FALSE
    )
  }
}

# Consolidate raw pixel data & wide summary report
raw_metrics_long <- do.call(rbind, raw_scale_data)
raw_metrics_long$Scale <- as.factor(raw_metrics_long$Scale)

scale_dependency_summary <- do.call(rbind, scale_records)
wide_report_all <- reshape(scale_dependency_summary, idvar = "Metric", timevar = "Scale", direction = "wide")

names(wide_report_all) <- gsub("Global_Mean\\.", "Mean_", names(wide_report_all))
names(wide_report_all) <- gsub("Global_SD\\.", "SD_", names(wide_report_all))

dynamic_cols <- "Metric"
for (scale in unique(scale_dependency_summary$Scale)) {
  dynamic_cols <- c(dynamic_cols, paste0("Mean_", scale), paste0("SD_", scale))
}
wide_report_all <- wide_report_all[, dynamic_cols]
wide_report_all <- wide_report_all[order(wide_report_all$Metric), ]

# Report card
print(wide_report_all, row.names = FALSE)
# This shows how the mean and sd of the metrics behave as change scales (1m, 5m, 10m)
# Q: How do you interpret this?

# Plot
plot_scale_comparison <- function(rasters_list, metric_name, metric_label, pal = viridis::viridis(50)) {
  r1  <- rasters_list[["1m"]][[metric_name]]
  r5  <- rasters_list[["5m"]][[metric_name]]
  r10 <- rasters_list[["10m"]][[metric_name]]
  
  shared_min <- min(c(terra::minmax(r1), terra::minmax(r5), terra::minmax(r10)), na.rm = TRUE)
  shared_max <- max(c(terra::minmax(r1), terra::minmax(r5), terra::minmax(r10)), na.rm = TRUE)
  if (is.infinite(shared_min) || is.infinite(shared_max) || shared_min == shared_max) {
    shared_min <- 0; shared_max <- 1
  }
  
  par(mfrow = c(1, 3), mar = c(2, 2, 3, 2))
  plot(r1,  col = pal, axes = FALSE, range = c(shared_min, shared_max), main = paste0(metric_label, " (1m)"))
  plot(r5,  col = pal, axes = FALSE, range = c(shared_min, shared_max), main = paste0(metric_label, " (5m)"))
  plot(r10, col = pal, axes = FALSE, range = c(shared_min, shared_max), main = paste0(metric_label, " (10m)"))
  par(mfrow = c(1, 1))
}

plot_scale_comparison(scale_rasters_list, "meanht",    "MEAN",     viridis::magma(50))
# Q: How do you interpret this fhd plot?
# I included only one plot here, for FHD, take a couple mins to explore and plot some of the others too
# Then we will come back and chat as a group

# Let's rework this so that we can assess whether these differences are significant
# Kruskal-Wallis (like a non-parametric ANOVA), and Dunn’s Post-Hoc Test with a Bonferroni correction

target_metrics <- setdiff(names(raw_metrics_long), "Scale")
significance_records <- list()

if (nrow(raw_metrics_long) > 50000) {
  cat("   • Notice: Large pixel matrix detected. Sub-sampling to 50,000 spatial nodes for efficiency.\n")
  set.seed(42)
  raw_metrics_long <- raw_metrics_long[sample(1:nrow(raw_metrics_long), 50000), ]
}

for (metric in target_metrics) {
  formula_obj <- as.formula(paste(metric, "~ Scale"))
  
  kw_test <- kruskal.test(formula_obj, data = raw_metrics_long)
  p_val_global <- kw_test$p.value
  
  p_1m_5m <- p_5m_10m <- p_1m_10m <- 1.0
  
  if (p_val_global < 0.05) {
    dunn_res <- tryCatch({
      FSA::dunnTest(formula_obj, data = raw_metrics_long, method = "bonferroni")$res
    }, error = function(e) NULL)
    
    if (!is.null(dunn_res)) {
      p_1m_5m  <- dunn_res$P.adj[dunn_res$Comparison == "1m - 5m"]
      p_5m_10m <- dunn_res$P.adj[dunn_res$Comparison == "5m - 10m"]
      p_1m_10m <- dunn_res$P.adj[dunn_res$Comparison == "1m - 10m"]
      
      if(length(p_1m_5m) == 0)  p_1m_5m  <- dunn_res$P.adj[dunn_res$Comparison == "5m - 1m"]
      if(length(p_5m_10m) == 0) p_5m_10m <- dunn_res$P.adj[dunn_res$Comparison == "10m - 5m"]
      if(length(p_1m_10m) == 0) p_1m_10m <- dunn_res$P.adj[dunn_res$Comparison == "10m - 1m"]
    }
  }
  
  significance_records[[length(significance_records) + 1]] <- data.frame(
    Metric        = metric,
    Global_P      = format.pval(p_val_global, digits = 3, eps = 0.001),
    Sig_1m_vs_5m  = ifelse(isTRUE(p_1m_5m < 0.05), "Significant", "NS"),
    Sig_5m_vs_10m = ifelse(isTRUE(p_5m_10m < 0.05), "Significant", "NS"),
    Sig_1m_vs_10m = ifelse(isTRUE(p_1m_10m < 0.05), "Significant", "NS"),
    stringsAsFactors = FALSE
  )
}

significance_summary <- do.call(rbind, significance_records)
significance_summary <- significance_summary[order(significance_summary$Metric), ]

# Report card
print(significance_summary, row.names = FALSE)

# This table tells you which forest metrics are constant as you change grid size
# And which ones shift based on pixel size (these are scale-dependent)

# Next, lets tests whether neighboring pixels are independent forest measurements or not
# Exploratory spatial autocorrelation module with Moran's I
run_spatial_autocorrelation_audit <- function(scale_rast_obj, scale_label) {
  cat(sprintf("\nAuditing Spatial Autocorrelation Structure at scale [%s]...\n", scale_label))
  
  spatial_df <- as.data.frame(scale_rast_obj, xy = TRUE, na.rm = TRUE)
  
  if (nrow(spatial_df) > 8000) {
    cat(sprintf("   • Notice: %s layer is dense (%s cells). Cropping contiguous 90m x 90m center window.\n", 
                scale_label, nrow(spatial_df)))
    x_mid <- median(spatial_df$x)
    y_mid <- median(spatial_df$y)
    spatial_df <- spatial_df[abs(spatial_df$x - x_mid) <= 45 & abs(spatial_df$y - y_mid) <= 45, ]
  }
  
  spatial_sf <- sf::st_as_sf(spatial_df, coords = c("x", "y"), crs = terra::crs(scale_rast_obj))
  
  coords         <- sf::st_coordinates(spatial_sf)
  knn_links      <- spdep::knearneigh(coords, k = 4)
  neighbors      <- spdep::knn2nb(knn_links)
  weights_matrix <- spdep::nb2listw(neighbors, style = "W")
  
  target_metrics <- setdiff(names(spatial_df), c("x", "y"))
  moran_records  <- list()
  
  for (metric in target_metrics) {
    variable_vector <- spatial_sf[[metric]]
    
    if (sum(is.finite(variable_vector)) < 10 || sd(variable_vector, na.rm = TRUE) == 0) next
    
    moran_test <- spdep::moran.test(
      variable_vector, 
      weights_matrix, 
      alternative = "greater",
      na.action   = na.omit
    )
    
    moran_records[[length(moran_records) + 1]] <- data.frame(
      Scale       = scale_label,
      Metric      = metric,
      Moran_I     = round(moran_test$estimate[["Moran I statistic"]], 3),
      Expectation = round(moran_test$estimate[["Expectation"]], 4),
      Z_Score     = round(moran_test$statistic, 2),
      P_Value     = format.pval(moran_test$p.value, digits = 3, eps = 0.001),
      stringsAsFactors = FALSE
    )
  }
  
  return(do.call(rbind, moran_records))
}

moran_1m  <- run_spatial_autocorrelation_audit(scale_rasters_list[["1m"]],  "1m")
moran_5m  <- run_spatial_autocorrelation_audit(scale_rasters_list[["5m"]],  "5m")
moran_10m <- run_spatial_autocorrelation_audit(scale_rasters_list[["10m"]], "10m")

moran_all_scales <- rbind(moran_1m, moran_5m, moran_10m)

moran_wide <- reshape(
  moran_all_scales[, c("Metric", "Scale", "Moran_I")],
  idvar     = "Metric",
  timevar   = "Scale",
  direction = "wide"
)
names(moran_wide) <- gsub("Moran_I\\.", "MoranI_", names(moran_wide))
moran_wide <- moran_wide[order(moran_wide$Metric), ]

# Report card
print(moran_wide, row.names = FALSE)
# By assessing how Moran's I changes with pixel size,
# you can identify the resolution at which neighboring cells stop capturing the same information
# and start capturing independent information.
# ...important for avoiding pseudoreplication and non-independence.

# Q: How do you interpret this?
# What pixel size would you recommend?

# Let's move on to some feature detection
# We are going to detect and characterize trees
# This is using an object-oriented feature approach

# Helper function for geometry compilation
calc_canopy_hull_area <- function(x, y) {
  if (length(unique(x)) < 3 || length(unique(y)) < 3) return(0.0)
  ch_idx <- chull(x, y)
  cx <- x[ch_idx]
  cy <- y[ch_idx]
  n  <- length(cx)
  area <- abs(sum(cx[1:(n-1)] * cy[2:n]) + cx[n] * cy[1] - sum(cy[1:(n-1)] * cx[2:n]) - cy[n] * cx[1]) / 2
  return(area)
}

# Dynamic search window filter configuration
lmf_variable_window <- function(x) { x * 0.1 + 3.5 }
tree_tops <- lidR::locate_trees(las_24_normalized, algorithm = lidR::lmf(ws = lmf_variable_window))

# Object geometry segmentation
algo_segment <- lidR::dalponte2016(chm_24_spikefree, tree_tops)
las_segmented <- lidR::segment_trees(las_24_normalized, algo_segment)
# Q: What are lidR::dalponte2016 and lidR::segment_trees doing?

# Feature compilation
individual_tree_features <- lidR::crown_metrics(
  las_segmented, 
  func = ~list(
    Max_H      = max(Z),
    Mean_H     = mean(Z),
    Tree_Top_X = X[which.max(Z)][1], 
    Tree_Top_Y = Y[which.max(Z)][1],
    Crown_Area = calc_canopy_hull_area(X, Y)
  )
)

# Promote to target layout dataframe matrix
tree_feature_matrix <- as.data.frame(individual_tree_features)

# Check 
print(head(tree_feature_matrix, 5))

# Plot check
# Fix display background to strip elevation noise blocks if needed
chm_clean_display <- terra::clamp(chm_24_spikefree, lower = 0, upper = 35)

plot(chm_clean_display, 
     col = terra::map.pal("viridis", 100), 
     range = c(0, 35),
     main = "Optimized Individual Tree Feature Delineation Map (2024)",
     xlab = "UTM Easting (X)", 
     ylab = "UTM Northing (Y)")

if(require(sf)) {
  # Subset and clamp tree symbol values strictly inside the mapping engine 
  plotting_tree_data <- tree_feature_matrix[tree_feature_matrix$Max_H >= 5, ]
  plotting_tree_data$Cex_Size <- terra::clamp(plotting_tree_data$Max_H, lower = 5, upper = 35) / 18
  
  dominant_sf <- sf::st_as_sf(plotting_tree_data)
  
  # Plot refined, cleanly proportioned nodes
  plot(sf::st_geometry(dominant_sf), 
       pch = 21, 
       bg = "red", 
       col = "black", 
       cex = plotting_tree_data$Cex_Size, 
       add = TRUE)
  
  # Append white identifiers exclusively onto dominant emergent canopy crowns (> 22m)
  dominant_leaders <- plotting_tree_data[plotting_tree_data$Max_H > 22, ]
  if(nrow(dominant_leaders) > 0) {
    text(dominant_leaders$Tree_Top_X, dominant_leaders$Tree_Top_Y, 
         labels = dominant_leaders$treeID, 
         pos = 3, 
         cex = 0.65, 
         col = "white", 
         font = 2)
  }
}

legend("topleft", legend = c("Tree Top (Scaled to Height)"), 
       pch = 21, pt.bg = "red", col = "black", bg = "white", cex = 0.8)

# Now let's append structural & allometric traits to segmented trees

# Helper function for within-crown FHD
calc_tree_fhd <- function(z) {
  z_crown <- z[z >= 1.3]
  if (length(z_crown) < 5) return(NA_real_)
  
  breaks <- seq(1.0, ceiling(max(z_crown)) + 1, by = 1)
  counts <- table(cut(z_crown, breaks = breaks))
  p <- counts / sum(counts)
  p <- p[p > 0]
  
  if (length(p) <= 1) return(0.0)
  return(-sum(p * log(p)) / log(length(p)))
}

# Helper function for crown perimeter and circularity
calc_crown_shape <- function(x, y) {
  if (length(unique(x)) < 3 || length(unique(y)) < 3) {
    return(list(perim = 0.0, circ = NA_real_))
  }
  ch_idx <- chull(x, y)
  cx <- x[ch_idx]
  cy <- y[ch_idx]
  n  <- length(cx)
  
  area  <- abs(sum(cx[1:(n-1)] * cy[2:n]) + cx[n] * cy[1] - 
                 sum(cy[1:(n-1)] * cx[2:n]) - cy[n] * cx[1]) / 2
  dx    <- c(diff(cx), cx[1] - cx[n])
  dy    <- c(diff(cy), cy[1] - cy[n])
  perim <- sum(sqrt(dx^2 + dy^2))
  circ  <- if (perim > 0) (4 * pi * area) / (perim^2) else NA_real_
  
  return(list(perim = perim, circ = circ))
}

# Wrapper function for `lidR::crown_metrics()`
extract_extended_tree_traits <- function(X, Y, Z, Intensity) {
  z_crown <- Z[Z >= 1.3]
  max_h   <- max(Z)
  cbh     <- if (length(z_crown) >= 3) quantile(z_crown, 0.10, names = FALSE) else min(Z)
  c_depth <- max(0, max_h - cbh)
  shape   <- calc_crown_shape(X, Y)
  
  list(
    N_Returns         = length(Z),
    P95_H             = round(quantile(Z, 0.95, names = FALSE), 2),
    Crown_Base_H      = round(cbh, 2),
    Crown_Depth       = round(c_depth, 2),
    Live_Crown_Ratio  = round(c_depth / max_h, 3),
    Crown_Perim_m     = round(shape$perim, 2),
    Crown_Circularity = round(shape$circ, 3),
    Z_SD              = round(sd(Z), 2),
    Z_IQR             = round(IQR(Z), 2),
    Tree_FHD          = round(calc_tree_fhd(Z), 3),
    Mean_Intensity    = round(mean(Intensity), 1),
    SD_Intensity      = round(sd(Intensity), 1)
  )
}
# Q: you may have seen this earlier, but what are crown metrics?

# Call `crown_metrics()` function
extended_crown_sf <- lidR::crown_metrics(
  las_segmented,
  geom = "convex",
  func = ~extract_extended_tree_traits(X, Y, Z, Intensity)
)

# Clean geometry and join attributes to polygons
extended_traits_df       <- sf::st_drop_geometry(extended_crown_sf) # <--- ADD THIS LINE
tree_df_clean            <- sf::st_drop_geometry(sf::st_as_sf(tree_feature_matrix))
tree_feature_matrix_full <- merge(tree_df_clean, extended_traits_df, by = "treeID", all.x = TRUE)

tree_feature_matrix_full$Crown_Radius_m <- round(sqrt(tree_feature_matrix_full$Crown_Area / pi), 2)
tree_feature_matrix_full$Crown_Vol_m3   <- round((2/3) * tree_feature_matrix_full$Crown_Area * tree_feature_matrix_full$Crown_Depth, 2)
tree_feature_matrix_full$Est_AGB_kg     <- round(0.18 * (tree_feature_matrix_full$Max_H ^ 1.85) * (tree_feature_matrix_full$Crown_Area ^ 0.65), 1)

tree_crowns_enriched_sf <- merge(extended_crown_sf[, "treeID"], tree_feature_matrix_full, by = "treeID")

# Plot crowns coloured by traits
valid_crowns <- tree_crowns_enriched_sf[
  !sf::st_is_empty(tree_crowns_enriched_sf) &
    !is.na(tree_crowns_enriched_sf$Max_H) &
    tree_crowns_enriched_sf$Max_H >= 5 &
    tree_crowns_enriched_sf$Crown_Area >= 1.0, 
]

plot(valid_crowns["Crown_Vol_m3"], 
     pal     = viridis::plasma, 
     nbreaks = 20, 
     border  = NA,
     main    = "Crown Volume (m³)", 
     reset   = FALSE)

plot(valid_crowns["Tree_FHD"], 
     pal     = viridis::magma, 
     nbreaks = 20, 
     border  = NA,
     main    = "Within-Crown FHD", 
     reset   = FALSE)

plot(valid_crowns["Est_AGB_kg"], 
     pal     = viridis::mako, 
     nbreaks = 20, 
     border  = NA,
     main    = "Estimated Tree Biomass", 
     reset   = FALSE)

# Q: What other traits can you plot?
plot(valid_crowns["Mean_Intensity"], 
     pal     = viridis::mako, 
     nbreaks = 20, 
     border  = NA,
     main    = "Mean Intensity", 
     reset   = FALSE)


# Let's move these trees into feature space now
# We are going to do some multidimensional tree trait ordination

# Select key traits
pca_cols <- c(
  "Max_H", "Mean_H", "Crown_Area", "Crown_Depth", "Live_Crown_Ratio",
  "Crown_Circularity", "Z_SD", "Tree_FHD", "Mean_Intensity", "Est_AGB_kg"
)

# Filter to validated trees (>= 5m tall, >= 1 m² crown) with complete trait records
pca_input_df <- tree_feature_matrix_full[
  tree_feature_matrix_full$Max_H >= 5 &
    tree_feature_matrix_full$Crown_Area >= 1.0, 
]
pca_input_df <- pca_input_df[complete.cases(pca_input_df[, pca_cols]), ]

# Run Standardized PCA (center = TRUE, scale. = TRUE puts meters, %, and intensity on equal footing)
pca_res <- prcomp(pca_input_df[, pca_cols], center = TRUE, scale. = TRUE)
var_exp <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2)), 1)

# Quick check
cat(sprintf("📊 Variance Explained: PC1 = %s%% | PC2 = %s%% | PC3 = %s%% (Cumulative = %s%%)\n",
            var_exp[1], var_exp[2], var_exp[3], sum(var_exp[1:3])))

# Discover natural groupings via K-Means Clustering (k = 3 structural classes)
set.seed(2026)
km_fit <- kmeans(pca_res$x[, 1:3], centers = 3, nstart = 25)
pca_input_df$Struct_Cluster <- factor(paste0("Cluster ", km_fit$cluster))
# Q: What is you change this to more or less classes?

# Print Cluster Trait Profiles (Mean values per cluster to interpret ecological meaning)
cluster_profiles <- aggregate(pca_input_df[, pca_cols], by = list(Cluster = pca_input_df$Struct_Cluster), FUN = function(x) round(mean(x), 2))
print(cluster_profiles, row.names = FALSE)

# Biplot
scores   <- as.data.frame(pca_res$x[, 1:3])
loadings <- as.data.frame(pca_res$rotation[, 1:3])

# Scale arrows dynamically to fit cleanly inside the score cloud
arrow_scale <- min(
  (max(scores$PC1) - min(scores$PC1)) / (max(loadings$PC1) - min(loadings$PC1)),
  (max(scores$PC2) - min(scores$PC2)) / (max(loadings$PC2) - min(loadings$PC2))
) * 0.75

cluster_cols <- c("#1b9e77", "#d95f02", "#7570b3")
pt_colors    <- cluster_cols[as.numeric(pca_input_df$Struct_Cluster)]

par(mfrow = c(1, 1))
plot(scores$PC1, scores$PC2,
     col  = adjustcolor(pt_colors, alpha.f = 0.75),
     pch  = 19, cex = 1.1,
     xlab = sprintf("PC1 (%s%% variance)", var_exp[1]),
     ylab = sprintf("PC2 (%s%% variance)", var_exp[2]),
     main = "2D Tree Trait PCA Biplot (PC1 vs PC2)")
abline(h = 0, v = 0, col = "gray75", lty = "dashed")
# Overlay trait loading arrows
arrows(0, 0, loadings$PC1 * arrow_scale, loadings$PC2 * arrow_scale,
       length = 0.08, lwd = 1.8, col = "gray20")
text(loadings$PC1 * arrow_scale * 1.12, loadings$PC2 * arrow_scale * 1.12,
     labels = rownames(loadings), cex = 0.72, font = 2, col = "black")
legend("bottomright", legend = levels(pca_input_df$Struct_Cluster),
       col = cluster_cols, pch = 19, bg = "white", cex = 0.8)

#Triplot
if (requireNamespace("scatterplot3d", quietly = TRUE)) {
  s3d <- scatterplot3d::scatterplot3d(
    scores$PC1, scores$PC2, scores$PC3,
    color = pt_colors, pch = 19, angle = 55,
    xlab  = sprintf("PC1 (%s%%)", var_exp[1]),
    ylab  = sprintf("PC2 (%s%%)", var_exp[2]),
    zlab  = sprintf("PC3 (%s%%)", var_exp[3]),
    main  = "3D Tree Trait Triplot (PC1-PC3)"
  )
  # Project loading vectors into 3D space
  origin_3d <- s3d$xyz.convert(0, 0, 0)
  tips_3d   <- s3d$xyz.convert(loadings$PC1 * arrow_scale, loadings$PC2 * arrow_scale, loadings$PC3 * arrow_scale)
  arrows(origin_3d$x, origin_3d$y, tips_3d$x, tips_3d$y, length = 0.06, col = "gray25", lwd = 1.4)
  text(tips_3d$x, tips_3d$y, labels = rownames(loadings), cex = 0.65, font = 2, pos = 3)
} else {
  # Fallback PC1 vs PC3 biplot if scatterplot3d is not installed
  plot(scores$PC1, scores$PC3,
       col  = adjustcolor(pt_colors, alpha.f = 0.75),
       pch  = 19, cex = 1.1,
       xlab = sprintf("PC1 (%s%% variance)", var_exp[1]),
       ylab = sprintf("PC3 (%s%% variance)", var_exp[3]),
       main = "Tree Trait PCA (PC1 vs PC3)")
  abline(h = 0, v = 0, col = "gray75", lty = "dashed")
  arrows(0, 0, loadings$PC1 * arrow_scale, loadings$PC3 * arrow_scale,
         length = 0.08, lwd = 1.8, col = "gray20")
  text(loadings$PC1 * arrow_scale * 1.12, loadings$PC3 * arrow_scale * 1.12,
       labels = rownames(loadings), cex = 0.72, font = 2)
}

par(mfrow = c(1, 1))

# Map these clusters back onto the forest canopy
crowns_clustered_sf <- merge(
  valid_crowns[, "treeID"],
  pca_input_df[, c("treeID", "Struct_Cluster")],
  by = "treeID"
)

plot(crowns_clustered_sf["Struct_Cluster"],
     pal    = cluster_cols,
     border = "gray30",
     main   = "Spatial Distribution of Multidimensional Tree Clusters")
# Q: What are these clusters capturing

# For ease of interpretation... you might want these plots
terra::plotRGB(
  msi_rgb,
  r = 1, g = 2, b = 3,
  stretch = "lin",
  axes    = FALSE,
  main    = "Multispectral RGB (2016)"
)

chm_16_display <- terra::clamp(chm_16_spikefree, lower = 0, upper = 35)
terra::plot(
  chm_16_display,
  col   = viridis::viridis(50),
  range = c(0, 35),
  axes  = FALSE,
  main  = "Spike-Free LiDAR Canopy Height Model (2016, m)"
)


# Let's move on to hyperspectral 
# Check the structural metadata of your hyperspectral raster stack
cat("--- RASTER LAYER QUANTITY ---\n")
print(terra::nlyr(hsi_template))

cat("\n--- FIRST 5 LAYER NAMES ---\n")
print(head(names(hsi_template), 5))

cat("\n--- RANGE OF PIXEL VALUES (FIRST BAND) ---\n")
print(terra::global(hsi_template[[1]], c("min", "max"), na.rm = TRUE))

# Extract numeric wavelengths from all 325 layers
layer_names <- names(hsi_template)
extracted_wavelengths <- as.numeric(gsub(".*_([0-9.]+)(nm)?$", "\\1", layer_names))

# Print the full spectrum layout boundaries loaded in R
cat(sprintf("   • Total Registered Bands: %s\n", length(extracted_wavelengths)))
cat(sprintf("   • Minimum Wavelength:    %s nm\n", min(extracted_wavelengths, na.rm = TRUE)))
cat(sprintf("   • Maximum Wavelength:    %s nm\n", max(extracted_wavelengths, na.rm = TRUE)))

# Display a structured sample of the band spacing array
wavelength_sample <- data.frame(
  Band_Index = c(1, 50, 100, 150, 200, 250, 300, 325),
  Layer_Name = layer_names[c(1, 50, 100, 150, 200, 250, 300, 325)],
  Wavelength_nm = extracted_wavelengths[c(1, 50, 100, 150, 200, 250, 300, 325)]
)
print(wavelength_sample)

# Let's do a full spectrum PCA

# Ensure reflectance is clamped to [0, 1] (and verify hsi_template was flipped earlier)
layer_names           <- names(hsi_template)
extracted_wavelengths <- as.numeric(gsub(".*_([0-9.]+)(nm)?$", "\\1", layer_names))
hs_cube               <- terra::clamp(hsi_template, lower = 0, upper = 10000) / 10000

# Extracting all 325 spectral bands
crown_spec_raw <- terra::extract(
  hs_cube,
  terra::vect(valid_crowns),
  fun   = mean,
  na.rm = TRUE
)

# Combine treeID with the 325 band columns (drop terra's internal ID column)
spec_mat <- crown_spec_raw[, -1, drop = FALSE]
rownames(spec_mat) <- valid_crowns$treeID

# Remove trees with missing values and drop any zero-variance / masked bands
valid_tree_rows <- complete.cases(spec_mat)
spec_mat        <- spec_mat[valid_tree_rows, , drop = FALSE]
valid_tree_ids  <- valid_crowns$treeID[valid_tree_rows]

band_sds        <- apply(spec_mat, 2, sd, na.rm = TRUE)
active_bands    <- is.finite(band_sds) & band_sds > 1e-6
spec_mat_clean  <- spec_mat[, active_bands, drop = FALSE]
active_nm       <- extracted_wavelengths[active_bands]

# Check
cat(sprintf("✅ Retained %s valid trees across %s active spectral bands (dropped %s flat/masked bands).\n",
            nrow(spec_mat_clean), ncol(spec_mat_clean), sum(!active_bands)))

# Run full-spectrum PCA across all wavelengths
full_pca <- prcomp(spec_mat_clean, center = TRUE, scale. = FALSE) # Later, change this to scale. = FALSE
full_var <- round(100 * (full_pca$sdev^2 / sum(full_pca$sdev^2)), 1)

cat(sprintf("Full-Spectrum Variance Explained: PC1 = %s%% | PC2 = %s%% | PC3 = %s%% (Cumulative = %s%%)\n",
            full_var, full_var, full_var, sum(full_var[1:3])))
# You are going to have to scroll up to the top to see useful results here

# Cluster trees in the top 3 principal components
set.seed(2026)
full_km <- kmeans(full_pca$x[, 1:3], centers = 3, nstart = 25)
tree_spec_clusters <- data.frame(
  treeID       = valid_tree_ids,
  Spec_Cluster = factor(paste0("Spec Cluster ", full_km$cluster))
)
print(table(tree_spec_clusters$Spec_Cluster))
# Q: What does this tell you?

# Plot prep
# Compute exact % variance explained directly from full_pca$sdev
var_pct  <- round(100 * (full_pca$sdev^2 / sum(full_pca$sdev^2)), 1)
scores   <- as.data.frame(full_pca$x[, 1:3])
loadings <- as.data.frame(full_pca$rotation[, 1:3])
rownames(loadings) <- paste0(round(active_nm, 1), "nm")

# Select top 5 drivers of PC1 AND top 5 drivers of PC2 separately
# Space out indices slightly (by at least 3 bands) so adjacent 5nm duplicates don't crowd
pick_spaced_top <- function(vec, n_pick = 5, min_gap = 4) {
  ord <- order(abs(vec), decreasing = TRUE)
  chosen <- c()
  for (idx in ord) {
    if (all(abs(idx - chosen) >= min_gap)) chosen <- c(chosen, idx)
    if (length(chosen) == n_pick) break
  }
  return(chosen)
}

top_pc1  <- pick_spaced_top(loadings$PC1, n_pick = 5, min_gap = 5)
top_pc2  <- pick_spaced_top(loadings$PC2, n_pick = 5, min_gap = 5)
top_idx  <- unique(c(top_pc1, top_pc2))
top_load <- loadings[top_idx, ]

# Scale arrows dynamically to span the plot clearly
scale_x <- (max(abs(scores$PC1)) / max(abs(top_load$PC1))) * 0.65
scale_y <- (max(abs(scores$PC2)) / max(abs(top_load$PC2))) * 0.65

spec_cols <- c("#e7298a", "#66a61e", "#e6ab02")
pt_cols   <- spec_cols[as.numeric(tree_spec_clusters$Spec_Cluster)]

# Plot 2D Biplot with single-value % variance labels
plot(scores$PC1, scores$PC2,
     col  = adjustcolor(pt_cols, alpha.f = 0.85),
     pch  = 19, cex = 1.2,
     xlab = paste0("PC1 (", var_pct[1], "% variance)"),
     ylab = paste0("PC2 (", var_pct[2], "% variance)"),
     main = "Full-Spectrum Tree PCA Biplot (Top PC1 & PC2 Drivers)")

# grid(col = "gray88", lty = "dotted")
# abline(h = 0, v = 0, col = "gray70", lty = "dashed")
# You can turn the above lines "on" if you prefer

# Compute scaled arrow coordinates
tip_x <- top_load$PC1 * scale_x
tip_y <- top_load$PC2 * scale_y

arrows(0, 0, tip_x, tip_y, length = 0.08, lwd = 1.6, col = "gray25")

# Spread labels cleanly around arrow tips
text(tip_x * 1.12, tip_y * 1.12,
     labels = rownames(top_load),
     pos    = ifelse(abs(tip_x) > abs(tip_y), ifelse(tip_x >= 0, 4, 2), ifelse(tip_y >= 0, 3, 1)),
     cex    = 0.75, font = 2, col = "black")

legend("topright",
       legend = levels(tree_spec_clusters$Spec_Cluster),
       col    = spec_cols,
       pch    = 19,
       pt.cex = 1.1,
       cex    = 0.85,
       bg     = "white")

# Print the top drivers to console for easy inspection
cat("\n🎯 Top 5 Wavelengths Driving PC1:\n")
print(round(loadings[top_pc1, 1:2], 4))
cat("\n🎯 Top 5 Wavelengths Driving PC2:\n")
print(round(loadings[top_pc2, 1:2], 4))
# Q: How do you interpret this?
# Q: Go back up and change scale. = FALSE
# What does that do and how does it change your result?


# Let's calculate some VIs!
# Prep data
hs_cube <- hsi_template
hs_cube[hs_cube < 0] <- NA
hs_cube <- hs_cube / 1000

# Wavelength helper function
# Extracts the exact numeric nanometer value directly preceding the "nm" suffix
band_closest <- function(hs_raster, target_nm) {
  layer_names <- names(hs_raster)
  
  # Uses a regular expression to pull out the number right before "nm" (e.g., "513.9")
  wavelengths <- as.numeric(gsub(".*_([0-9.]+)(nm)?$", "\\1", layer_names))
  
  if (all(is.na(wavelengths))) {
    stop("Error: Could not extract numeric wavelengths from layer headers.")
  }
  
  chosen_band <- which.min(abs(wavelengths - target_nm))
  return(chosen_band)
}

# Target channels
blue        <- band_closest(hs_cube, 514) 
green       <- band_closest(hs_cube, 550)
red         <- band_closest(hs_cube, 670)
red_edge    <- band_closest(hs_cube, 720)
nir         <- band_closest(hs_cube, 800)
swir_2      <- band_closest(hs_cube, 2200) 

# Index-specific tracking bands
refl_700    <- band_closest(hs_cube, 700)  # For MCARI
refl_650    <- band_closest(hs_cube, 650)  # For Anthocyanins (ACI)
refl_695    <- band_closest(hs_cube, 695)  # For Plant Stress Index (PSI)
refl_760    <- band_closest(hs_cube, 760)

# Compute VIs
ndvi  <- (hs_cube[[nir]] - hs_cube[[red]]) / (hs_cube[[nir]] + hs_cube[[red]])
gndvi <- (hs_cube[[nir]] - hs_cube[[green]]) / (hs_cube[[nir]] + hs_cube[[green]])
ndre  <- (hs_cube[[nir]] - hs_cube[[red_edge]]) / (hs_cube[[nir]] + hs_cube[[red_edge]])
mcari <- ((hs_cube[[refl_700]] - hs_cube[[red]]) - 0.2 * (hs_cube[[refl_700]] - hs_cube[[green]])) * (hs_cube[[refl_700]] / hs_cube[[red]])
aci   <- hs_cube[[refl_650]] / hs_cube[[green]]
psi   <- hs_cube[[refl_695]] / hs_cube[[refl_760]]
vari  <- (hs_cube[[green]] - hs_cube[[red]]) / (hs_cube[[green]] + hs_cube[[red]] - hs_cube[[blue]])
nbr   <- (hs_cube[[nir]] - hs_cube[[swir_2]]) / (hs_cube[[nir]] + hs_cube[[swir_2]])

# Consolidate them
hs_indices <- c(ndvi, gndvi, ndre, mcari, aci, psi, vari, nbr)
names(hs_indices) <- c("NDVI", "GNDVI", "NDRE", "MCARI", "ACI", "PSI", "VARI", "NBR")

# And plot them
old_par <- par(no.readonly = TRUE)
par(mfrow = c(2, 4), mar = c(2, 2, 3, 2)) 
vi_palette <- colorRampPalette(c("firebrick", "gold", "forestgreen"))(100)

for (i in 1:terra::nlyr(hs_indices)) {
  current_vi <- hs_indices[[i]]
  vi_name    <- names(current_vi)
  
  # Smooth out pixel-level salt-and-pepper noise using a 3x3 moving window median filter
  filtered_vi <- terra::focal(current_vi, w = 3, fun = "median", na.rm = TRUE)
  
  val_bounds <- tryCatch({
    as.numeric(terra::quantile(filtered_vi, probs = c(0.02, 0.98), na.rm = TRUE))
  }, error = function(e) {
    c(0, 1)
  })
  
  lower_bound <- val_bounds[1]
  upper_bound <- val_bounds[2]
  
  if(is.na(lower_bound) || is.na(upper_bound) || lower_bound == upper_bound) {
    lower_bound <- 0
    upper_bound <- 1
  }
  
  vi_display_layer <- terra::clamp(filtered_vi, lower = lower_bound, upper = upper_bound)
  
  plot(vi_display_layer,
       col = vi_palette,
       range = c(lower_bound, upper_bound),
       main = paste0(i, ". ", vi_name),
       axes = FALSE,          
       box = TRUE,            
       legend = TRUE)         
}
par(old_par)

# Explore, calculate and visualize some other VIs of interest
# https://github.com/awesome-spectral-indices/awesome-spectral-indices 

# Spectral diversity: back to feature space

# Prep
hs_cube <- hsi_template
hs_cube[hs_cube < 0] <- NA
hs_cube <- hs_cube / 1000

# Extract pure continuous digital number spectrum table rows, dropping mask NAs
pure_spectra <- terra::values(hs_cube, na.rm = TRUE)
layer_names  <- names(hs_cube)

# Extract numeric wavelengths dynamically from headers for vector mapping
wavelength_vector <- as.numeric(gsub(".*_([0-9.]+)(nm)?$", "\\1", layer_names))

# PCA again
pca_res   <- prcomp(pure_spectra, scale. = TRUE)
pixel_pcs <- as.data.frame(pca_res$x[, 1:3]) # Retain top 3 principal components

# Dynamic summary extraction to prevent console text wrapping errors
pca_importance <- summary(pca_res)$importance
pca_df         <- as.data.frame(pca_res$x[, 1:2])

# Plot
scores_df   <- as.data.frame(pca_res$x[, 1:2])
arrows_full <- as.data.frame(pca_res$rotation[, 1:2]) %>%
  mutate(Wavelength = wavelength_vector) %>%
  
  # FIXED: Unified all SWIR subdivisions into a single cohesive region
  mutate(Region = case_when(
    Wavelength >= 400  & Wavelength < 500  ~ "Blue",
    Wavelength >= 500  & Wavelength < 600  ~ "Green",
    Wavelength >= 600  & Wavelength < 680  ~ "Red",
    Wavelength >= 680  & Wavelength < 750  ~ "Red Edge",
    Wavelength >= 750  & Wavelength < 960  ~ "NIR",
    TRUE                                   ~ "SWIR"
  )) %>%
  mutate(Region = factor(Region, levels = c("Blue", "Green", "Red", "Red Edge", "NIR", "SWIR")))

# Adjust scaling parameters so vectors fill out the frame nicely
max_score <- max(abs(scores_df$PC1), abs(scores_df$PC2))
max_arrow <- max(abs(arrows_full$PC1), abs(arrows_full$PC2))
auto_scale_factor <- (max_score / max_arrow) * 0.7 

arrows_full <- arrows_full %>%
  mutate(
    x_end = PC1 * auto_scale_factor,
    y_end = PC2 * auto_scale_factor
  )

# Simplified color palette mapping SWIR to a single uniform tone
biplot_colors <- c(
  "Blue"     = "#1f78b4", 
  "Green"    = "#33a02c", 
  "Red"      = "#e31a1c",
  "Red Edge" = "#ff7f00", 
  "NIR"      = "#6a3d9a", 
  "SWIR"     = "#7f7f7f"   # Uniform stone gray for the entire SWIR region
)

# Render updated graph canvas
biplot_graph_fixed <- ggplot() +
  # Increased alpha transparency and dot size to make the background canopy cloud crisp and legible
  geom_point(data = scores_df, aes(x = PC1, y = PC2), 
             alpha = 0.4, 
             size = 0.8, 
             color = "#2b4a5f") +
  
  # Overlay the color-coded spectral arrows
  geom_segment(data = arrows_full, 
               aes(x = 0, y = 0, xend = x_end, yend = y_end, color = Region),
               arrow = arrow(length = unit(0.12, "cm")), 
               linewidth = 0.6, alpha = 0.7) +
  
  scale_color_manual(values = biplot_colors) +
  theme_minimal() +
  labs(
    title = "PCA Biplot: Full Spectral Vectors & Canopy Cloud",
    subtitle = "Showing every hyperspectral channel's orientation relative to pixel layout variance",
    x = paste0("PC1 (", round(pca_importance[2, 1] * 100, 1), "% Variance Explained)"),
    y = paste0("PC2 (", round(pca_importance[2, 2] * 100, 1), "% Variance Explained)"),
    color = "Spectral Region"
  ) +
  theme(
    legend.position = "right", 
    plot.title = element_text(face = "bold")
  )

print(biplot_graph_fixed)

# Compute alpha diversity
# Total spectral variance (total niche spread)
pc_variances      <- apply(pixel_pcs, 2, var)
spectral_variance <- sum(pc_variances)

# Calculate niche centroid location
plot_centroid <- colMeans(pixel_pcs[, 1:3])

# Calculate Euclidean Distance to evaluate Functional Dispersion (FDis) natively
all_fdis_values <- sqrt(
  (pixel_pcs$PC1 - plot_centroid["PC1"])^2 + 
    (pixel_pcs$PC2 - plot_centroid["PC2"])^2 + 
    (pixel_pcs$PC3 - plot_centroid["PC3"])^2
)
mean_alpha_fdis <- mean(all_fdis_values)

# Quick report
cat("Spectral Data - Total Plot Spectral Variance:", round(spectral_variance, 4), "\n")
cat("Spectral Data - Alpha Diversity (Functional Dispersion):", round(mean_alpha_fdis, 4), "\n\n")

# Attach structural distance calculations back to matrix rows
pixel_pcs$Dispersion <- all_fdis_values

# Mkae some plots
# Alpha scatter density
p1 <- ggplot(pixel_pcs, aes(x = PC1, y = PC2, color = Dispersion)) +
  geom_point(alpha = 0.2, size = 0.6) +
  scale_color_viridis_c(option = "inferno", direction = -1) +
  annotate("path",
           x = mean_alpha_fdis * cos(seq(0, 2*pi, length.out = 100)),
           y = mean_alpha_fdis * sin(seq(0, 2*pi, length.out = 100)),
           color = "cyan", linewidth = 1, linetype = "longdash") +
  theme_minimal() +
  labs(
    title = "Alpha Diversity",
    subtitle = paste("Cyan ring tracks Mean Functional Dispersion:", round(mean_alpha_fdis, 2)),
    x = "PC1 Axis", y = "PC2 Axis", color = "Pixel Dispersion"
  ) +
  theme(plot.title = element_text(face = "bold"), legend.position = "right")

# Niche spread components
variance_df <- data.frame(
  Component = factor(names(pc_variances), levels = c("PC1", "PC2", "PC3")),
  Variance  = pc_variances
)

p2 <- ggplot(variance_df, aes(x = Component, y = Variance, fill = Component)) +
  geom_col(color = "black", alpha = 0.8, width = 0.5) +
  scale_fill_manual(values = c("PC1" = "#4daf4a", "PC2" = "#377eb8", "PC3" = "#ff7f00")) +
  geom_text(aes(label = round(Variance, 2)), vjust = -0.5, fontface = "bold") +
  theme_minimal() +
  labs(
    title = "Variance components",
    subtitle = paste("Total Plot Variance =", round(spectral_variance, 2)),
    x = "Niche Dimensions", y = "Variance (Spread)"
  ) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")

# Frequency density tail
p3 <- ggplot(pixel_pcs, aes(x = Dispersion)) +
  geom_density(fill = "seagreen", alpha = 0.5, color = "darkgreen", linewidth = 1) +
  geom_vline(xintercept = mean_alpha_fdis, color = "cyan", linetype = "dashed", linewidth = 1.2) +
  theme_minimal() +
  labs(
    title = "Distribution of spectral dispersion",
    subtitle = "Peak shows the dominant canopy signature; the long tail represents unique forest features",
    x = "Spectral Distance to Centroid (Dispersion Value)", y = "Density"
  ) +
  theme(plot.title = element_text(face = "bold"))

# Compile and visualize
master_dashboard <- (p1 + p2) / p3 + patchwork::plot_layout(heights = c(2, 1))
print(master_dashboard)

# Let's try some spectral phenotyping
# Prep
hs_cube <- hsi_template / 1000  # Scale cube to true 0-1 reflectance

# Locate cell index numbers that contain actual numeric data
# This acts as a permanent geographic anchor independent of float values
valid_canopy_cells <- which(!is.na(terra::values(hs_cube[[1]])))

# Extract matrix data using these locked cell index numbers
pure_spectra_clean <- terra::values(hs_cube)[valid_canopy_cells, ]

# Run an un-scaled PCA model to capture absolute canopy features
pca_res_calibrated <- prcomp(pure_spectra_clean, scale. = FALSE)

# Extract top components and calculate plot-level functional dispersion
pixel_pcs_new <- as.data.frame(pca_res_calibrated$x[, 1:3])
pca_importance <- summary(pca_res_calibrated)$importance

plot_centroid <- colMeans(pixel_pcs_new[, 1:3])
all_fdis_values <- sqrt((pixel_pcs_new$PC1 - plot_centroid["PC1"])^2 + 
                          (pixel_pcs_new$PC2 - plot_centroid["PC2"])^2 + 
                          (pixel_pcs_new$PC3 - plot_centroid["PC3"])^2)
mean_alpha_fdis <- mean(all_fdis_values)
pixel_pcs_new$Dispersion <- all_fdis_values

# NDVI for interpretation
pure_red <- pure_spectra_clean[, red]
pure_nir <- pure_spectra_clean[, nir]

# Clean up low-light data shadow drop vectors before division math
pure_red[pure_red <= 0] <- NA
pure_nir[pure_nir <= 0] <- NA

matrix_ndvi <- (pure_nir - pure_red) / (pure_nir + pure_red)
pixel_pcs_new$NDVI <- as.numeric(matrix_ndvi)

# Run K-means canopy phenotype segmentation
set.seed(2026)
k_mix <- kmeans(pixel_pcs_new[, c("PC1", "PC2", "PC3")], centers = 4, nstart = 25)
# Note that here I have four centres

# Prep plot
hsi_pheno_raster <- hs_cube[[1]]
terra::values(hsi_pheno_raster) <- NA
names(hsi_pheno_raster) <- "Spectral_Phenotypes"

# Map the cluster vector assignments to their exact geographic cell positions
terra::values(hsi_pheno_raster)[valid_canopy_cells] <- k_mix$cluster

# And plot
cluster_palette <- c("#e41a1c", "#377eb8", "#4daf4a", "#984ea3") 

old_par <- par(no.readonly = TRUE)
par(mfrow = c(1, 3), mar = c(2, 2, 4, 4))

# Reflectance RGB
terra::plotRGB(hs_cube, r = red, g = green, b = blue, 
               stretch = "lin", main = "True Reflectance RGB", axes = FALSE)

# Continuous Canopy NDVI Structure
terra::plot(ndvi, col = rev(terrain.colors(50)), 
            main = "Canopy NDVI Profile", axes = FALSE, box = TRUE)

# Phenotypes Map
terra::plot(hsi_pheno_raster, col = cluster_palette, 
            main = "Spectral Phenotypes", axes = FALSE, box = TRUE, type = "classes")
par(old_par)

# What does this look like back in multivariate space?

# Assign the cluster IDs to the active data frame name (pixel_pcs_new)
pixel_pcs_new$Cluster <- as.factor(k_mix$cluster)
cluster_spatial_colors <- c("1" = "#e41a1c", "2" = "#377eb8", "3" = "#4daf4a", "4" = "#984ea3")

# Changed data targets from pixel_pcs to pixel_pcs_new across all panels
p_panel_a <- ggplot(pixel_pcs_new, aes(x = PC1, y = PC2, color = Dispersion)) +
  geom_point(alpha = 0.5, size = 1.0) +
  scale_color_viridis_c(option = "inferno", direction = -1) +
  annotate("path", x = mean_alpha_fdis * cos(seq(0, 2*pi, length.out = 100)),
           y = mean_alpha_fdis * sin(seq(0, 2*pi, length.out = 100)),
           color = "cyan", linewidth = 0.8, linetype = "longdash") +
  theme_minimal() +
  labs(title = "Functional Dispersion", subtitle = "Distance to plot core profile",
       x = "PC1 Axis", y = "PC2 Axis", color = "Dispersion") +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

p_panel_b <- ggplot(pixel_pcs_new[!is.na(pixel_pcs_new$NDVI), ], aes(x = PC1, y = PC2, color = NDVI)) +
  geom_point(alpha = 0.5, size = 1.0) +
  scale_color_gradientn(colors = rev(terrain.colors(50)), limits = c(0.4, 1.0)) +
  theme_minimal() +
  labs(title = "NDVI Profile", subtitle = "A measure of greenness",
       x = "PC1 Axis", y = "PC2 Axis", color = "NDVI") +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

p_panel_c <- ggplot(pixel_pcs_new, aes(x = PC1, y = PC2, color = Cluster)) +
  geom_point(alpha = 0.5, size = 1.0) +
  scale_color_manual(values = cluster_spatial_colors) +
  theme_minimal() +
  labs(title = "Phenotype Partitioning", subtitle = "K-means discrete boundary slices",
       x = "PC1 Axis", y = "PC2 Axis", color = "Cluster ID") +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

multivariate_master_dashboard <- p_panel_a + p_panel_b + p_panel_c
# Plot the dashboard
print(multivariate_master_dashboard)
