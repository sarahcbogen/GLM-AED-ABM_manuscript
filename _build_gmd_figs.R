# build_gmd_plots.R
# Author: S. Bogen
#
# Generates plot files for GMD manuscript
# Assumes all simulations have already been run.
# Notes on GMD requirements - no figure limit. fonts should be included in 
#                             figure files, etc

# Libraries --------------------------------------------------------------------

library(purrr)
library(dplyr)
library(ncdf4)
library(ggplot2)
library(tidyr)
library(patchwork)
library(glmtools) # GLEON version - also depends on GLMr
library(ggh4x) # For facet grid in bio feedback plot
library(scales)

# Setup ------------------------------------------------------------------------

setwd("~/Desktop/phyto_workspace/GLM-AED-ABM_manuscript")
particles_nc <- "./sims/sim_main/output/output.nc"
particles_glm_nml <- "./sims/sim_main/glm4.nml"
noParts_nc <- "./sims/sim_noParts/output/output.nc"

# Time range for simulation output
sim_start_str <- '2013-07-02 00:00:00'
sim_end_str <- '2016-12-31 23:00:00'

# Time range for plotting and analysis
plt_start_str <- '2015-01-01 00:00:00'
plt_end_str <- '2016-12-31 23:00:00'

nc <- ncdf4::nc_open(particles_nc)

# Data prep functions ----------------------------------------------------------

# TODO: document these helper functions

# Old, slow function
get_particle_data <- function(times, nc_obj){
  
  # Create base grid - assuming 10000 slots. CAN THIS BE EXTRACTED?
  time_vector <- times[[1]]
  slotIDs <- 1:10000
  base_grid <- expand.grid(
    date = time_vector,
    slotID = slotIDs,
    KEEP.OUT.ATTRS = FALSE
  )
  
  # Define particle variables of interest
  var_names <- c("particle_ptid", "particle_status", "particle_flag", 
                 "particle_height", "particle_vvel", "particle_c", "particle_n", 
                 "particle_pho", "particle_chl", "particle_num", "particle_cdiv", 
                 "particle_topt", "particle_lnalphachl", "particle_grp")
  
  # Extract and combine the variables
  long_df <- var_names %>%
    map_dfc(function(v) {
      
      mat <- ncvar_get(nc_obj, v)
      mat_transposed <- t(mat)
      vec <- as.vector(mat_transposed)
      
      tibble(!!v := vec)
      
    }) %>%
    # Bind the variables back to the coordinate grid
    bind_cols(base_grid, .)
  
  # Filter for only active particles
  long_df_raw <- long_df
  long_df <- long_df_raw %>%
    filter(particle_status == 1) 
  
  long_df
  
}

# New, fast function
get_particle_data <- function(times, nc_obj, target_dates = NULL) {
  
  # Extract full time vector
  time_vector <- times[[1]]
  
  # 1. Filter time indices upfront
  if (!is.null(target_dates)) {
    # Matches dates (e.g., "2015-01-01") against time_vector
    time_indices <- which(as.Date(time_vector) %in% as.Date(target_dates))
  } else {
    time_indices <- seq_along(time_vector)
  }
  
  target_time_vector <- time_vector[time_indices]
  
  # Check if target times are contiguous to optimize NetCDF disk reads
  is_contiguous <- length(time_indices) > 0 && all(diff(time_indices) == 1)
  
  # Define particle variables of interest
  var_names <- c("particle_ptid", "particle_status", "particle_flag", 
                 "particle_height", "particle_vvel", "particle_c", "particle_n", 
                 "particle_pho", "particle_chl", "particle_num", "particle_cdiv", 
                 "particle_topt", "particle_lnalphachl", "particle_grp",
                 "particle_par", "particle_tem", "particle_no3", "particle_nh4", "particle_frp")
  
  # Helper to slice variable prior to transposition and vectorization
  get_var_vector <- function(v) {
    if (is_contiguous) {
      # Read ONLY the required target hours directly from file
      mat <- ncvar_get(
        nc_obj, v, 
        start = c(1, min(time_indices)), 
        count = c(-1, length(time_indices))
      )
    } else {
      # Read variable and immediately slice target indices in memory
      mat <- ncvar_get(nc_obj, v)[, time_indices, drop = FALSE]
    }
    
    mat_transposed <- t(mat)
    as.vector(mat_transposed)
  }
  
  # 2. Extract slot count dynamically (answers: CAN THIS BE EXTRACTED?)
  sample_mat <- if (is_contiguous) {
    ncvar_get(nc_obj, var_names[1], start = c(1, min(time_indices)), count = c(-1, length(time_indices)))
  } else {
    ncvar_get(nc_obj, var_names[1])[, time_indices, drop = FALSE]
  }
  
  n_slots <- dim(sample_mat)[1]
  slotIDs <- seq_len(n_slots)
  
  # 3. Build grid using ONLY target times and dynamic slots
  base_grid <- expand.grid(
    date = target_time_vector,
    slotID = slotIDs,
    KEEP.OUT.ATTRS = FALSE
  )
  
  # 4. Bind sliced variables directly and filter active particles
  long_df <- var_names %>%
    map_dfc(~ tibble(!!.x := get_var_vector(.x))) %>%
    bind_cols(base_grid, .) %>%
    filter(particle_status == 1)
  
  long_df
}

particles_glm_nml <- "./sims/sim_main/glm4.nml"

# Function to extract a numeric vector from a namelist line
get_nml_vec <- function(file_path, var_name) {
  lines <- readLines(file_path)
  target_line <- grep(paste0("^\\s*", var_name, "\\s*="), lines, value = TRUE)
  
  # Remove 'var_name =' and split by commas
  raw_vals <- sub(paste0("^\\s*", var_name, "\\s*=\\s*"), "", target_line)
  as.numeric(trimws(unlist(strsplit(raw_vals, ","))))
}

# Extract vectors
H <- get_nml_vec(particles_glm_nml, "H")
A <- get_nml_vec(particles_glm_nml, "A")


get_hyps_curve <- function(){
  
  # H-A bathymetery data for FCR from glm4.nml (in m and m^2)
  # CAN THIS BE EXTRACTED FROM NML?
  H <- c(497.683, 497.983, 498.283, 498.683, 498.983, 499.283, 499.583, 
         499.883, 500.183, 500.483, 500.783, 501.083, 501.383, 501.683, 
         501.983, 502.283, 502.583, 502.883, 503.183, 503.483, 503.783, 
         504.083, 504.383, 504.683, 505.083, 505.383, 505.683, 505.983, 
         506.283, 506.583, 506.983)
  A <- c(0, 61.408883, 494.615572, 1201.23579, 2179.597283, 3239.620513, 
         4358.358439, 5637.911458, 6929.077352, 8228.697419, 9469.324081, 
         10811.30792, 12399.67051, 14484.22802, 16834.20941, 19631.05422, 
         22583.1399, 25790.70893, 28442.99667, 31155.95008, 36269.3312, 
         42851.13714, 51179.89109, 59666.85885, 68146.39437, 76424.14457, 
         85430.25429, 95068.47603, 103030.4489, 111302.1604, 119880.9164)
  
  # Vectorized Volume Slicing Setup
  n <- length(H)
  A1 <- A[-n]       # Areas excluding the last row
  A2 <- A[-1]       # Areas excluding the first row
  dH <- diff(H)     # Differences between consecutive heights
  
  # Calculate Slice Volumes (in m^3)
  v_trapezoidal <- dH * (A1 + A2) / 2
  v_conical <- (dH / 3) * (A1 + A2 + sqrt(A1 * A2))
  
  # Compute Cumulative Volumes (Prepend 0 for the bottom elevation)
  cum_trap <- c(0, cumsum(v_trapezoidal))
  cum_cone <- c(0, cumsum(v_conical))
  
  # Build final data frame
  reservoir_curve <- data.frame(Height = H - 497.683, area = A, 
                                CumVol_Trapezoidal = cum_trap, 
                                CumVol_Conical = cum_cone)
  
  reservoir_curve
}

calc_all_concentrations <- function(df_particles, df_volume, bin_width = NULL, 
                                    output_format = "long") {
  # 1. Sort bathymetry data
  df_vol <- df_volume[order(df_volume$Height), ]
  
  # 2. Define height layers and layer volumes
  if (!is.null(bin_width)) {
    max_h <- max(df_vol$Height)
    breaks <- seq(0, max_h, by = bin_width)
    if (tail(breaks, 1) < max_h) breaks <- c(breaks, max_h)
    
    # Interpolate cumulative trapezoidal volume at regular breaks
    cum_vol_interp <- approx(x = df_vol$Height, y = df_vol$CumVol_Trapezoidal, 
                             xout = breaks, rule = 2)$y
    
    layers <- data.frame(
      h_lower = breaks[-length(breaks)],
      h_upper = breaks[-1],
      cum_vol_lower = cum_vol_interp[-length(cum_vol_interp)],
      cum_vol_upper = cum_vol_interp[-1]
    )
  } else {
    # Use original bathymetry table height steps
    layers <- data.frame(
      h_lower = head(df_vol$Height, -1),
      h_upper = tail(df_vol$Height, -1),
      cum_vol_lower = head(df_vol$CumVol_Trapezoidal, -1),
      cum_vol_upper = tail(df_vol$CumVol_Trapezoidal, -1)
    )
  }
  
  # Calculate layer volume in m3 and convert to mL (1 m3 = 1e6 mL)
  layers$layer_vol_m3 <- layers$cum_vol_upper - layers$cum_vol_lower
  layers$layer_vol_ml <- layers$layer_vol_m3 * 1e6
  layers$height_mid   <- (layers$h_lower + layers$h_upper) / 2
  layers$height_label <- sprintf("%.2f - %.2f m", layers$h_lower, layers$h_upper)
  
  # 3. Bin particles by height
  all_breaks <- unique(c(layers$h_lower[1], layers$h_upper))
  
  df_particles$height_bin <- cut(
    df_particles$particle_height, 
    breaks = all_breaks, 
    include.lowest = TRUE, 
    labels = layers$height_label
  )
  
  # 4. Aggregate all particle totals and calculate concentrations simultaneously
  grid_long <- df_particles %>%
    filter(!is.na(height_bin)) %>%
    group_by(date, height_bin) %>%
    summarise(
      total_cells  = sum(particle_num, na.rm = TRUE),
      total_carbon = sum(particle_c * particle_num, na.rm = TRUE),
      total_chl    = sum(particle_chl * particle_num, na.rm = TRUE),
      total_n      = sum(particle_n * particle_num, na.rm = TRUE),
      total_pho    = sum(particle_pho * particle_num, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    complete(
      date, height_bin, 
      fill = list(
        total_cells = 0, total_carbon = 0, 
        total_chl = 0, total_n = 0, total_pho = 0
      )
    ) %>%
    left_join(layers, by = c("height_bin" = "height_label")) %>%
    mutate(
      conc_cells_per_ml  = total_cells / layer_vol_ml,
      conc_uM_carbon_per_L = (total_carbon / layer_vol_ml) * 0.001,
      conc_chl_per_ml    = total_chl / layer_vol_ml, # Need to check this unit!
      conc_uM_n_per_L      = (total_n / layer_vol_ml) * 0.001,
      conc_uM_pho_per_L    = (total_pho / layer_vol_ml) * 0.001
    ) %>%
    select(
      date, height_bin, height_mid, h_lower, h_upper, layer_vol_m3, layer_vol_ml,
      total_cells, total_carbon, total_chl, total_n, total_pho,
      conc_cells_per_ml, conc_uM_carbon_per_L, conc_chl_per_ml, conc_uM_n_per_L, conc_uM_pho_per_L
    )
  
  # 5. Return in requested format
  if (output_format == "wide") {
    conc_cols <- c("conc_cells_per_ml", "conc_uM_carbon_per_L", "conc_chl_per_ml", "conc_uM_n_per_L", "conc_uM_pho_per_L")
    return(
      grid_long %>% 
        pivot_wider(
          id_cols = date, 
          names_from = height_bin, 
          values_from = all_of(conc_cols), 
          values_fill = 0
        )
    )
  }
  
  return(grid_long)
}

# Plotting functions -----------------------------------------------------------

# TODO: document these helper functions

# ggplot wrapper for Date axes
scale_x_date_monthly <- function(expand = c(0, 0), ...) {
  scale_x_date(
    expand = expand,
    breaks = function(limits) {
      start <- as.Date(cut(min(limits, na.rm = TRUE), "month")) + 14
      seq(start, max(limits, na.rm = TRUE), by = "1 month")
    },
    labels = function(dates) substr(format(dates, "%B"), 1, 1),
    ...
  )
}

# ggplot wrapper for coloring by group
scale_color_groups <- function(...) {
  scale_color_manual(
    values = c(
      "greens"  = "#2ca02c",
      "diatoms"    = "#1f77b4",
      "cyanobacteria" = "#9467bd",
      "total"   = "#333333"
    ),
    ...
  )
}

# Diff plot functions
get_var_diff <- function(nc_file, baseline_file, var_name) {
  
  load_and_clean <- function(file_path) {
    
    get_var(file = file_path, var_name = var_name) %>%
      filter(DateTime >= plt_start_str & DateTime <= plt_end_str) %>%
      pivot_longer(
        cols = starts_with(paste0(var_name, ".elv_")),
        names_to = "elevation",
        names_prefix = paste0(var_name, ".elv_"),
        values_to = "value"
      ) %>%
      mutate(
        elevation = as.numeric(elevation),
        depth = 9.3 - elevation,
        DateTime = as.Date(DateTime)
      )
  }
  
  # Load both datasets
  df_main <- load_and_clean(nc_file)
  df_base <- load_and_clean(baseline_file)
  
  # Calculate difference and return standardized data frame
  df_main %>%
    mutate(diff = value - df_base$value) %>%
    select(DateTime, elevation, depth, diff)
}

# Add particle plotting function

# Add wc plotting function

# Data prep --------------------------------------------------------------------

sim_times_df <- data.frame("DateTime" = seq(as.POSIXct(sim_start_str, tz = "UTC"), 
                                            as.POSIXct(sim_end_str, tz = "UTC"), 
                                            by = "day"))
## Particle data ----
particle_data <- get_particle_data(sim_times_df, nc) %>% 
  filter(date >= plt_start_str & date <= plt_end_str)

## TODO: Hypsometry ----
# MAKE SURE HYPSOMETRY CURVE IS CORRECT - PULL IT FROM NML IF POSSIBLE.
reservoir_curve <- get_hyps_curve()

## Particle concentrations ----
particle_conc_df <- calc_all_concentrations(particle_data, reservoir_curve, 
                                            bin_width = 0.2, 
                                            output_format = "long") %>%
  mutate(date = as.Date(date)) %>%
  filter(h_lower > (1))  # Filter out bottommost layers

## TODO: In-situ data prep here ----

baseSize <- 7

# Figure 3 ---------------------------------------------------------------------

## (a) Cell count time series by group ----

particle_summary_count <- particle_data %>%
  group_by(date) %>%
  summarise(
    greens = sum(particle_num[particle_grp == 1], na.rm = TRUE),
    diatoms = sum(particle_num[particle_grp == 2], na.rm = TRUE),
    cyanobacteria = sum(particle_num[particle_grp == 3], na.rm = TRUE),
    total = sum(particle_num, na.rm = TRUE),
    .groups = "drop"
  )

p_count <- ggplot(particle_summary_count, aes(x = date)) +
  geom_line(aes(y = greens, color = "greens"), linewidth = 0.5) +
  geom_line(aes(y = diatoms, color = "diatoms"), linewidth = 0.5) +
  geom_line(aes(y = cyanobacteria, color = "cyanobacteria"), linewidth = 0.5) +
  geom_line(aes(y = total, color = "total"), linewidth = 0.5, linetype = "dotted") +
  scale_color_groups() +
  scale_x_date_monthly() +
  labs(x = "Time (month)", y = "cell count", color = "group", title = "(a)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.position = "none")

## (b) Chl time series by group ----

particle_summary_chl <- particle_data %>%
  mutate(total_particle_chl_g = (particle_chl * particle_num) * 1e-12) %>%
  group_by(date) %>%
  summarise(
    greens = sum(total_particle_chl_g[particle_grp == 1], na.rm = TRUE),
    diatoms = sum(total_particle_chl_g[particle_grp == 2], na.rm = TRUE),
    cyanobacteria = sum(total_particle_chl_g[particle_grp == 3], na.rm = TRUE),
    total = sum(total_particle_chl_g, na.rm = TRUE),
    .groups = "drop"
  )

p_chl <- ggplot(particle_summary_chl, aes(x = date)) +
  geom_line(aes(y = greens, color = "greens"), linewidth = 0.5) +
  geom_line(aes(y = diatoms, color = "diatoms"), linewidth = 0.5) +
  geom_line(aes(y = cyanobacteria, color = "cyanobacteria"), linewidth = 0.5) +
  geom_line(aes(y = total, color = "total"), 
            linewidth = 0.5, linetype = "dotted") +
  scale_color_groups(breaks = c("greens", "diatoms", "cyanobacteria", "total")) +
  scale_x_date_monthly() +
  labs(x = "Time (month)", y = "total cell chl (g)", 
       color = "group", title = "(b)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.position = "inside", legend.justification = c("left", "top"),
        legend.title = element_blank(), legend.key.width = unit(0.4, "cm"),
        legend.key.height = unit(0.2, "cm"), 
        legend.text = element_text(margin = margin(l = 1, unit = "pt")), 
        legend.key.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0), 
        legend.box.margin = margin(0, 0, 0, 0))

## (c) Cell heat map ----

cell_heat <- ggplot(particle_conc_df) +
  geom_rect(aes(xmin = date - 0.5, xmax = date + 0.5, ymin = 9.3 - h_upper, 
                ymax = 9.3 - h_lower, fill = conc_cells_per_ml / 1000)) +
  scale_x_date_monthly() +
  scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
  scale_fill_viridis_c(name = NULL, na.value = "pink", option = "turbo",
                       guide = guide_colorbar(barwidth = unit(0.25, "cm"),
                                              barheight = unit(3, "cm"), )) +
  labs(x = "Time (month)", y = "Depth (m)", title = "(c)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.box.spacing = unit(0.05, "cm"), legend.ticks = element_blank(),
        legend.axis.line = element_blank()) +
  annotate("label", 
           x = min(particle_conc_df$date, na.rm = TRUE), y = 0.95,
           label = expression(10^3 ~ "cells / mL"), 
           hjust = 0, vjust = 0, 
           color = "white", 
           fill = "black",      # Background color
           alpha = 0.6,        # Transparency (0 = fully transparent, 1 = solid)
           label.padding = unit(0.2, "lines")) # Adjust internal padding
  # annotate("text", x = min(particle_conc_df$date, na.rm = TRUE),  y = 0.8,
  #          label = expression(10^3 ~ "cells / mL"), hjust = 0, vjust = 0, 
  #          color = "white")

## (d) particle trajectories -----

# TODO: need to modify wrapper approach to group numbers/names/colors

# Select a random subset of 200 particles
set.seed(1234)
rand_ptids <- sample(unique(particle_data$particle_ptid), 200)

particle_data_subset <- particle_data %>%
  filter(particle_ptid %in% rand_ptids) %>%
  mutate(particle_grp = factor(particle_grp, levels = c(1, 2, 3), 
                               labels = c("greens", "diatoms", "cyanobacteria")))

traj <- ggplot(particle_data_subset, 
               aes(x = date, y = 9.3 - particle_height, group = particle_ptid, 
                   color = as.factor(particle_grp))) +
  geom_line(alpha = 0.3, linewidth = 0.25) +
  scale_color_groups() +
  scale_x_date_monthly() +
  scale_y_reverse() + 
  coord_cartesian(ylim = c(9.3, 0)) +
  theme_bw(base_size = baseSize) +
  theme(legend.position = "none") +
  labs(title = "(d)", x = "Time (month)", y = "Depth (m)")

## Full figure ----

fig_3 <- (p_count / cell_heat) | (p_chl / traj)

# fig_3

# save figure
ggsave(filename = "figures/fig_3.png", plot = fig_3, width = 14, height = 9, 
       units = "cm", dpi = 300)
ggsave(filename = "figures/fig_3.pdf", plot = fig_3, width = 14, height = 9, 
       units = "cm", dpi = 300)

# Clean up space
rm(particle_summary_count, p_count, particle_summary_chl, cell_heat, p_chl,
   traj, rand_ptids, particle_data_subset, fig_3)

# Figure 4 ---------------------------------------------------------------------

## (a) Water temp heat map ----

water_temp_long <- get_var(particles_nc, "temp") %>%
  filter(DateTime >= plt_start_str & DateTime <= plt_end_str) %>%
  pivot_longer(cols = starts_with("temp.elv_"), names_to = "elevation",
               names_prefix = "temp.elv_", values_to = "temp") %>%
  mutate(elevation = as.numeric(elevation), depth = 9.3 - elevation, 
         DateTime = as.Date(DateTime))

wt <- ggplot(filter(water_temp_long, depth <= 8.3), 
                   aes(x = DateTime, y = depth, fill = temp)) +
  geom_tile() +
  scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
  scale_x_date_monthly() +
  scale_fill_viridis_c(name = NULL, na.value = "pink", option = "turbo",
                       guide = guide_colorbar(barwidth = unit(0.25, "cm"),
                                              barheight = unit(3, "cm"), )) +
  labs(title = "(a)", x = "Time (month)", y = "Depth (m)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.box.spacing = unit(0.05, "cm"), legend.ticks = element_blank(),
        legend.axis.line = element_blank()) +
  annotate("label", 
           x = min(particle_conc_df$date, na.rm = TRUE), y = 0.95,
           label = " Temp (°C)", 
           hjust = 0, vjust = 0, 
           color = "white", 
           fill = "black",      # Background color
           alpha = 0.6,        # Transparency (0 = fully transparent, 1 = solid)
           label.padding = unit(0.2, "lines")) # Adjust internal padding
  # annotate("text", x = min(particle_conc_df$date, na.rm = TRUE),  y = 0.8,
  #          label = " Temp (°C)", hjust = 0, vjust = 0, 
  #          color = "white")

## (b) PAR heat map ----

light_long <- get_var(particles_nc, "ENV_par") %>%
  filter(DateTime >= plt_start_str & DateTime <= plt_end_str) %>%
  pivot_longer(cols = starts_with("ENV_par.elv_"), names_to = "elevation",
               names_prefix = "ENV_par.elv_", values_to = "par") %>%
  mutate(elevation = as.numeric(elevation), depth = 9.3 - elevation,
         DateTime = as.Date(DateTime))

wL <- ggplot(filter(light_long, depth <= 8.3), 
       aes(x = DateTime, y = depth, fill = par)) +
  geom_tile() +
  scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
  scale_x_date_monthly() +
  scale_fill_viridis_c(name = NULL, na.value = "pink", option = "turbo",
                       guide = guide_colorbar(barwidth = unit(0.25, "cm"),
                                              barheight = unit(3, "cm"), )) +
  labs(title = "(b)", x = "Time (month)", y = "Depth (m)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.box.spacing = unit(0.05, "cm"), legend.ticks = element_blank(),
        legend.axis.line = element_blank()) +
  annotate("label", 
           x = min(particle_conc_df$date, na.rm = TRUE), y = 0.95,
           label = "PAR (W/m²)", 
           hjust = 0, vjust = 0, 
           color = "white", 
           fill = "black",      # Background color
           alpha = 0.6,        # Transparency (0 = fully transparent, 1 = solid)
           label.padding = unit(0.2, "lines")) # Adjust internal padding


## (c) DIN heat map ----

water_nit_long <- get_var(file = particles_nc, var_name = "NIT_nit") %>%
  filter(DateTime >= plt_start_str & DateTime <= plt_end_str) %>%
  pivot_longer(cols = starts_with("NIT_nit.elv_"), names_to = "elevation",
               names_prefix = "NIT_nit.elv_", values_to = "nit") %>%
  mutate(elevation = as.numeric(elevation), depth = 9.3 - elevation,
         DateTime = as.Date(DateTime))

water_amm_long <- get_var(file = particles_nc, var_name = "NIT_amm") %>%
  filter(DateTime >= plt_start_str & DateTime <= plt_end_str) %>%
  pivot_longer(cols = starts_with("NIT_amm.elv_"), names_to = "elevation",
               names_prefix = "NIT_amm.elv_", values_to = "amm") %>%
  mutate(elevation = as.numeric(elevation), depth = 9.3 - elevation,
         DateTime = as.Date(DateTime))

# Create DIN variables 
water_din_long <- data.frame("DateTime" = water_nit_long$DateTime,
                             "elevation" = water_nit_long$elevation,
                             "din" = water_nit_long$nit + water_amm_long$amm,
                             "depth" = water_nit_long$depth)

din <- ggplot(filter(water_din_long, depth <= 8.3), 
       aes(x = DateTime, y = depth, fill = din)) +
  geom_tile() +
  scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
  scale_x_date_monthly() +
  scale_fill_viridis_c(name = NULL, na.value = "pink", option = "turbo",
                       guide = guide_colorbar(barwidth = unit(0.25, "cm"),
                                              barheight = unit(3, "cm"), )) +
  labs(title = "(c)", x = "Time (month)", y = "Depth (m)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.box.spacing = unit(0.05, "cm"), legend.ticks = element_blank(),
        legend.axis.line = element_blank()) +
  annotate("label", 
           x = min(particle_conc_df$date, na.rm = TRUE), y = 0.95,
           label = expression(" DIN (" * mu * "mol N/L)"), 
           hjust = 0, vjust = 0, 
           color = "white", 
           fill = "black",      # Background color
           alpha = 0.6,        # Transparency (0 = fully transparent, 1 = solid)
           label.padding = unit(0.2, "lines")) # Adjust internal padding
  # annotate("text", x = min(particle_conc_df$date, na.rm = TRUE),  y = 0.95,
  #          label = expression(" DIN (" * mu * "mol N/L)"), hjust = 0, vjust = 0, 
  #          color = "white")

## (d) FRP heat map ----

water_frp_long <- get_var(file = particles_nc, var_name = "PHS_frp") %>%
  filter(DateTime >= plt_start_str & DateTime <= plt_end_str) %>%
  pivot_longer(cols = starts_with("PHS_frp.elv_"), names_to = "elevation",
               names_prefix = "PHS_frp.elv_", values_to = "frp") %>%
  mutate(elevation = as.numeric(elevation), depth = 9.3 - elevation,
         DateTime = as.Date(DateTime))

frp <- ggplot(filter(water_frp_long, depth <= 8.3), 
              aes(x = DateTime, y = depth, fill = frp)) +
  geom_tile() +
  scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
  scale_x_date_monthly() +
  scale_fill_viridis_c(name = NULL, na.value = "pink", option = "turbo",
                       guide = guide_colorbar(barwidth = unit(0.25, "cm"),
                                              barheight = unit(3, "cm"), )) +
  labs(title = "(d)", x = "Time (month)", y = "Depth (m)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.box.spacing = unit(0.05, "cm"), legend.ticks = element_blank(),
        legend.axis.line = element_blank()) +
  annotate("label", 
           x = min(particle_conc_df$date, na.rm = TRUE), y = 0.95,
           label = expression(" FRP (" * mu * "mol P/L)"), 
           hjust = 0, vjust = 0, 
           color = "white", 
           fill = "black",      # Background color
           alpha = 0.6,        # Transparency (0 = fully transparent, 1 = solid)
           label.padding = unit(0.2, "lines")) # Adjust internal padding
  # annotate("text", x = min(particle_conc_df$date, na.rm = TRUE),  y = 0.95,
  #          label = expression(" FRP (" * mu * "mol P/L)"), hjust = 0, vjust = 0, 
  #          color = "white")

## Full figure ----
fig_4 <- (wt / din) | (wL / frp)

ggsave(filename = "figures/fig_4.pdf", plot = fig_4, width = 14, height = 9, 
       units = "cm", dpi = 300)
ggsave(filename = "figures/fig_4.png", plot = fig_4, width = 14, height = 9, 
       units = "cm", dpi = 300)

# Clean up space
rm(fig_4, wt, din, frp, wL, water_amm_long, water_din_long, water_nit_long,
   water_temp_long, light_long, water_frp_long)

# Figure 5 (physical feedback) -------------------------------------------------

# For all below:
# (simulation) - (base with no particles)

## TODO: make data prep function for heat maps
## TODO: make plotting function for heat maps

## (a) PAR diff ----

diff_par_long <- get_var_diff(particles_nc, noParts_nc, "ENV_par")

diff_par <- ggplot(filter(diff_par_long, depth <= 8.3), 
                   aes(x = DateTime, y = depth, fill = diff)) +
  geom_tile() +
  scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
  scale_x_date_monthly() +
  scale_fill_gradient2(name = NULL,
                       low = "#0072B2", mid = "#F0F0F0", high = "#D55E00",
    midpoint = 0, na.value = "white",
    guide = guide_colorbar(barwidth = unit(0.25, "cm"),
                           barheight = unit(3, "cm"))
  ) +
  labs(title = "(a)", x = "Time (month)", y = "Depth (m)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.box.spacing = unit(0.05, "cm"), legend.ticks = element_blank(),
        legend.axis.line = element_blank()) +
  annotate("text", x = min(particle_conc_df$date, na.rm = TRUE),  y = 0.95,
           label = expression(" " * Delta * "PAR (W/m²)"), hjust = 0, vjust = 0,
           color = "#333333")
# diff_par

## (b) Temp diff ----

diff_temp_long <- get_var_diff(particles_nc, noParts_nc, "temp")

diff_temp <- ggplot(filter(diff_temp_long, depth <= 8.3), 
                    aes(x = DateTime, y = depth, fill = diff)) +
  geom_tile() +
  scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
  scale_x_date_monthly() +
  scale_fill_gradient2(name = NULL,
                       low = "#0072B2", mid = "#F0F0F0", high = "#D55E00",
                       midpoint = 0, na.value = "white",
                       guide = guide_colorbar(barwidth = unit(0.25, "cm"),
                                              barheight = unit(3, "cm"))
  ) +
  labs(title = "(b)", x = "Time (month)", y = "Depth (m)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.box.spacing = unit(0.05, "cm"), legend.ticks = element_blank(),
        legend.axis.line = element_blank()) +
  annotate("text", x = min(particle_conc_df$date, na.rm = TRUE),  y = 0.95,
           label = expression(" " * Delta * "Temp (°C)"), hjust = 0, vjust = 0, 
           color = "#333333")


diff_temp

## Full figure ----

fig_5 <- (diff_par / diff_temp)

ggsave(filename = "figures/fig_5.pdf", plot = fig_5, width = 8.3, height = 9.5, 
       units = "cm", dpi = 300)
ggsave(filename = "figures/fig_5.png", plot = fig_5, width = 8.3, height = 9.5, 
       units = "cm", dpi = 300)

# Clean up space
rm(fig_5, diff_par_long, diff_temp, diff_temp_long, diff_par)

# Figure 6 (chem feedback) -----------------------------------------------------

# For all below:
# (simulation) - (base with no particles)

## (a) C heat map for ref ----

c_heat <- ggplot(particle_conc_df) +
  geom_rect(aes(xmin = date - 0.5, xmax = date + 0.5, ymin = 9.3 - h_upper, 
                ymax = 9.3 - h_lower, fill = conc_uM_carbon_per_L)) +
  scale_x_date_monthly() +
  scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
  scale_fill_viridis_c(name = NULL, na.value = "pink", option = "turbo",
                       guide = guide_colorbar(barwidth = unit(0.25, "cm"),
                                              barheight = unit(3, "cm"), )) +
  labs(x = "Time (month)", y = "Depth (m)", title = "(a)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.box.spacing = unit(0.05, "cm"), legend.ticks = element_blank(),
        legend.axis.line = element_blank()) +
  annotate("label", 
           x = min(particle_conc_df$date, na.rm = TRUE), y = 0.95,
           label = expression(" " * mu * "mol C / L"), 
           hjust = 0, vjust = 0, 
           color = "white", 
           fill = "black",      # Background color
           alpha = 0.6,        # Transparency (0 = fully transparent, 1 = solid)
           label.padding = unit(0.2, "lines")) # Adjust internal padding
  # annotate("text", x = min(particle_conc_df$date, na.rm = TRUE),  y = 0.95,
  #          label =expression(" " * mu * "mol C / L"), hjust = 0, vjust = 0, 
  #          color = "white")


## (c) DIN diffs ----

diff_nit_long <- get_var_diff(particles_nc, noParts_nc, "NIT_nit")
diff_amm_long <- get_var_diff(particles_nc, noParts_nc, "NIT_amm")
diff_DIN_long <- data.frame("DateTime" = diff_nit_long$DateTime,
                            "elevation" = diff_nit_long$elevation,
                            "depth" = diff_nit_long$depth,
                            "diff" = diff_nit_long$diff + diff_amm_long$diff)

diff_din <- ggplot(filter(diff_DIN_long, depth <= 8.3), 
                   aes(x = DateTime, y = depth, fill = diff)) +
  geom_tile() +
  scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
  scale_x_date_monthly() +
  scale_fill_gradient2(name = NULL,
                       low = "#0072B2", mid = "#F0F0F0", high = "#D55E00",
                       midpoint = 0, na.value = "white",
                       guide = guide_colorbar(barwidth = unit(0.25, "cm"),
                                              barheight = unit(3, "cm"))
  ) +
  labs(title = "(c)", x = "Time (month)", y = "Depth (m)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.box.spacing = unit(0.05, "cm"), legend.ticks = element_blank(),
        legend.axis.line = element_blank()) +
  annotate("text", x = min(particle_conc_df$date, na.rm = TRUE),  y = 0.95,
           label = expression(" " * Delta * "DIN (" * mu * "mol N/L)"), 
           hjust = 0, vjust = 0, 
           color = "#333333")
diff_din

## (e) FRP diffs ----

diff_frp_long <- get_var_diff(particles_nc, noParts_nc, "PHS_frp")

diff_frp <- ggplot(filter(diff_frp_long, depth <= 8.3), 
                   aes(x = DateTime, y = depth, fill = diff)) +
  geom_tile() +
  scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
  scale_x_date_monthly() +
  scale_fill_gradient2(name = NULL,
                       low = "#0072B2", mid = "#F0F0F0", high = "#D55E00",
                       midpoint = 0, na.value = "white",
                       guide = guide_colorbar(barwidth = unit(0.25, "cm"),
                                              barheight = unit(3, "cm"))
  ) +
  labs(title = "(e)", x = "Time (month)", y = "Depth (m)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.box.spacing = unit(0.05, "cm"), legend.ticks = element_blank(),
        legend.axis.line = element_blank()) +
  annotate("text", x = min(particle_conc_df$date, na.rm = TRUE),  y = 0.95,
           label = expression(" " * Delta * "FRP (" * mu * "mol P/L)"), 
           hjust = 0, vjust = 0, 
           color = "#333333")
diff_frp

## (b) POC diffs ----

diff_poc_long <- get_var_diff(particles_nc, noParts_nc, "OGM_poc")

diff_poc <- ggplot(filter(diff_poc_long, depth <= 8.3), aes(x = DateTime, 
                                                            y = depth, fill = diff)) +
  geom_tile() +
  scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
  scale_x_date_monthly() +
  scale_fill_gradient2(name = NULL,
                       low = "#0072B2", mid = "#F0F0F0", high = "#D55E00",
                       midpoint = 0, na.value = "white",
                       guide = guide_colorbar(barwidth = unit(0.25, "cm"),
                                              barheight = unit(3, "cm"))
  ) +
  labs(title = "(b)", x = "Time (month)", y = "Depth (m)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.box.spacing = unit(0.05, "cm"), legend.ticks = element_blank(),
        legend.axis.line = element_blank()) +
  annotate("text", x = min(particle_conc_df$date, na.rm = TRUE),  y = 0.95,
           label = expression(" " * Delta * "POC (" * mu * "mol C/L)"), 
           hjust = 0, vjust = 0, 
           color = "#333333")
diff_poc

## (d) PON diffs ----

diff_pon_long <- get_var_diff(particles_nc, noParts_nc, "OGM_pon")

diff_pon <- ggplot(filter(diff_pon_long, depth <= 8.3), 
                   aes(x = DateTime, y = depth, fill = diff)) +
  geom_tile() +
  scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
  scale_x_date_monthly() +
  scale_fill_gradient2(name = NULL,
                       low = "#0072B2", mid = "#F0F0F0", high = "#D55E00",
                       midpoint = 0, na.value = "white",
                       guide = guide_colorbar(barwidth = unit(0.25, "cm"),
                                              barheight = unit(3, "cm"))
  ) +
  labs(title = "(d)", x = "Time (month)", y = "Depth (m)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.box.spacing = unit(0.05, "cm"), legend.ticks = element_blank(),
        legend.axis.line = element_blank()) +
  annotate("text", x = min(particle_conc_df$date, na.rm = TRUE),  y = 0.95,
           label = expression(" " * Delta * "PON (" * mu * "mol N/L)"), 
           hjust = 0, vjust = 0, 
           color = "#333333")
diff_pon

## (f) POP diffs ----

diff_pop_long <- get_var_diff(particles_nc, noParts_nc, "OGM_pop")

diff_pop <- ggplot(filter(diff_pop_long, depth <= 8.3), 
                   aes(x = DateTime, y = depth, fill = diff)) +
  geom_tile() +
  scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
  scale_x_date_monthly() +
  scale_fill_gradient2(name = NULL,
                       low = "#0072B2", mid = "#F0F0F0", high = "#D55E00",
                       midpoint = 0, na.value = "white",
                       guide = guide_colorbar(barwidth = unit(0.25, "cm"),
                                              barheight = unit(3, "cm"))
  ) +
  labs(title = "(f)", x = "Time (month)", y = "Depth (m)") +
  theme_minimal(base_size = baseSize) +
  theme(legend.box.spacing = unit(0.05, "cm"), legend.ticks = element_blank(),
        legend.axis.line = element_blank()) +
  annotate("text", x = min(particle_conc_df$date, na.rm = TRUE),  y = 0.95,
           label = expression(" " * Delta * "POP (" * mu * "mol P/L)"), 
           hjust = 0, vjust = 0, 
           color = "#333333")
diff_pop

## Full Figure ----------

# C_HEAT, DIN, FRP
# POC, PON, POP

# Decide on 2x3 vs 3x2
fig_6 <- (c_heat / diff_poc) |
  (diff_din / diff_pon) |
  (diff_frp / diff_pop)

fig_6 <- (c_heat / diff_din / diff_frp) |
  (diff_poc / diff_pon / diff_pop)

ggsave(filename = "figures/fig_6.pdf", plot = fig_6, width = 14, height = 14, 
       units = "cm", dpi = 300)
ggsave(filename = "figures/fig_6.png", plot = fig_6, width = 14, height = 14, 
       units = "cm", dpi = 300)

# clean up space
rm(fig_6, c_heat, diff_din, diff_frp, diff_poc, diff_pon, diff_pop,
   diff_amm_long, diff_DIN_long, diff_frp_long, diff_nit_long, diff_poc_long,
   diff_pon_long, diff_pop_long)

# Figure 7 (bio feedback) ------------------------------------------------------

# choose focal days
winter_day_str <- "2015-01-03"
summer_day_str <- "2015-07-03"

times <- sim_times_df$DateTime

# set final output to NULL
final_df <- NULL

# Define files, sim names, and var names
file_paths <- c("sims/sim_main/output/output.nc", 
                "sims/sim_noParts/output/output.nc",
                "sims/sim_doubleKePhy/output/output.nc")
sim_names  <- c("particles_base", "noParts", "particles_doubledKePHY")
var_names  <- c("extc", "ENV_par", "temp", "ENV_layer_vol",
                "PAM_green_NPPc",
                "PAM_cold_NPPc",
                "PAM_warm_NPPc",
                "PAM_green_C", "PAM_cold_C", "PAM_warm_C") 

# grid of every combination of simulation and variable
param_grid <- tibble(
  file_path = file_paths,
  sim_name  = sim_names
) %>%
  expand_grid(var_name = var_names)

# data wrangling function
process_sim_data <- function(file_path, var_name, sim_name) {
  get_var(file = file_path, var_name = var_name) %>%
    pivot_longer(
      cols = starts_with(var_name),
      names_to = c("Var", "Elevation"),
      names_pattern = "(.*)\\.elv_(.*)",
      values_to = "Value"
    ) %>%
    mutate(
      DateTime = as.Date(DateTime),
      Elevation = as.numeric(Elevation),
      Sim = sim_name
    ) %>%
    filter(DateTime %in% as.Date(c(winter_day_str, summer_day_str))) %>%
    select(DateTime, Elevation, Value, Var, Sim)
}

# map across the paramter grid
final_df <- pmap_dfr(param_grid, process_sim_data)

# Sum over group-level diagnostic variables (just NPPc now)
final_df <- final_df %>%
  mutate(Var = if_else(Var %in% c("PAM_green_NPPc", "PAM_cold_NPPc", "PAM_warm_NPPc"), 
                       "PAM_NPPc", Var)) %>%
  group_by(DateTime, Elevation, Var, Sim) %>%
  summarise(Value = sum(Value, na.rm = TRUE), .groups = "drop")


# Calculate kbio

sim_kephy <- tibble::tribble(
  ~Sim,                     ~k_green, ~k_cold, ~k_warm,
  "noParts",                0.01,     0.01,    0.05,    # Replace with your actual values
  "particles_base",         0.01,     0.01,    0.05,
  "particles_doubledKePHY", 0.02,     0.02,    0.10
)

kbio_df <- final_df %>%
  filter(Var %in% c("PAM_green_C", "PAM_cold_C", "PAM_warm_C")) %>%
  left_join(sim_kephy, by = "Sim") %>%
  mutate(multiplier = case_when(
    Var == "PAM_green_C" ~ k_green,
    Var == "PAM_cold_C"  ~ k_cold,
    Var == "PAM_warm_C"  ~ k_warm
  )) %>%
  group_by(DateTime, Elevation, Sim) %>%
  summarise(Value = sum(Value * multiplier, na.rm = TRUE), .groups = "drop") %>%
  mutate(Var = "Kbio")

# Append Kbio back to your main dataframe
final_df <- bind_rows(final_df, kbio_df)

# **Also calculate total calories** - add that here.
# Calculate calories for each unique DateTime, Elevation, and Sim combination
calories_df <- final_df %>%
  filter(Var %in% c("ENV_layer_vol", "temp")) %>%
  pivot_wider(names_from = Var, values_from = Value) %>%
  mutate(
    Value = ENV_layer_vol * temp,
    Var = "calories"
  ) %>%
  select(DateTime, Elevation, Var, Sim, Value)

# Append the calculated rows back to final_df and drop ENV_layer_vol
final_df <- bind_rows(final_df, calories_df) 

final_df <- final_df %>% 
  filter(Elevation < 9.3 & Var != "ENV_layer_vol" &
           !(Var %in% c("PAM_green_C", "PAM_warm_C", "PAM_cold_C", "extc", "calories")))

# Levels
# final_vars <- unique(final_df$Var) # Default
final_vars <- c("Kbio", "ENV_par", "temp", "PAM_NPPc")

var_labels <- c(
  "temp"     = "Temperature~('°C')",
  "PAM_NPPc" = "NPP[c]~(mg~C~m^{-3}~d^{-1})",
  "ENV_par"  = "PAR~(W/m^2)",
  "Kbio"     = "K[bio]~(m^{-1})"
)

# wrangle combined data
plotdata_combined <- final_df %>%
  filter(DateTime %in% as.Date(c(winter_day_str, summer_day_str))) %>%
  mutate(
    Season = factor(
      if_else(DateTime == as.Date(winter_day_str), "Winter", "Summer"),
      levels = c("Winter", "Summer") # Sets vertical row order
    )
  ) %>%
  group_by(Season, Sim, Var, Elevation) %>%
  summarize(Value = mean(Value, na.rm = FALSE), .groups = "drop_last") %>%
  filter(!is.na(Value)) %>%
  mutate(Depth = max(Elevation, na.rm = TRUE) - Elevation) %>%
  ungroup() %>%
  mutate(Var = factor(Var, levels = final_vars))


panel_tags <- expand.grid(
  Var = levels(plotdata_combined$Var),
  Season = levels(plotdata_combined$Season)
) %>%
  arrange(Season, Var) %>%
  mutate(tag = paste0("(", letters[1:n()], ")"))

## Full figure ----

fig_7 <- ggplot(data = plotdata_combined, 
                aes(x = Value, y = Depth, group = Sim, color = Sim, linetype = Sim)) +
  scale_y_reverse() +
  geom_path(linewidth = 0.8) +
  
  # Tags placed OUTSIDE the panel box (above top border line)
  geom_text(
    data = panel_tags,
    aes(x = -Inf, y = -Inf, label = tag),
    inherit.aes = FALSE,
    hjust = 0,        # Aligned with left panel border
    vjust = -0.8,     # Negative vjust lifts text ABOVE the top panel line
    fontface = "bold",
    size = baseSize / .pt    # Converts 7 pt to ggplot's mm unit size
  ) +
  
  # Crucial: allows text to render outside the panel border box
  coord_cartesian(clip = "off") +
  
  facet_grid2(
    rows = vars(Season), 
    cols = vars(Var), 
    scales = "free", 
    independent = "x", 
    switch = "x",     # Moves headers to the bottom
    labeller = labeller(Var = as_labeller(var_labels, default = label_parsed))
  ) +
  theme_bw(base_size = 7) +
  scale_color_manual(
    name = "", 
    values = c("noParts" = "grey30", "particles_base" = "#0072B2", "particles_doubledKePHY" = "#D55E00"),
    labels = c("noParts" = "no particles", "particles_base" = "particles", "particles_doubledKePHY" = "10x KePHY")
  ) +
  scale_linetype_manual(
    name = "", 
    values = c("noParts" = "dotted", "particles_base" = "solid", "particles_doubledKePHY" = "solid"),
    labels = c("noParts" = "no particles", "particles_base" = "particles", "particles_doubledKePHY" = "10x KePHY")
  ) +
  theme(
    legend.position = c(0.08, 0.999),                        # Flushed to top-left corner
    legend.justification = c("left", "top"),
    legend.margin = margin(t = 0, r = 0, b = 0, l = 0),       # Removes top internal padding inside legend box
    legend.box.margin = margin(t = 0, r = 0, b = 0, l = 0),   # Removes outer margins around legend box
    legend.key.height = unit(0.3, "cm"),                    # Reduces vertical height of each legend key
    legend.spacing.y = unit(0, "cm"),                       # Eliminates extra vertical gap between items
    legend.background = element_blank(), 
    legend.key = element_blank(),
    strip.background = element_blank(), 
    strip.placement = "outside",
    strip.text = element_text(face = "bold", size = rel(1.1)), # Scales relative to base_size (7pt * 1.1 = 7.7pt)
    axis.title.x = element_blank(),
    panel.spacing.y = unit(1.8, "lines"), 
    plot.margin = margin(t = 15, r = 5, b = 5, l = 5)
  )

fig_7

# save figure
ggsave(filename = "figures/fig_7.pdf", plot = fig_7, width = 14, height = 9, 
       units = "cm", dpi = 300)

# Figure 8 (hourly) ------------------------------------------------------------

# Plotting functions

plot_light_vs_carbon <- function(df, title = "") {
  df_trajectories <- df %>%
    mutate(particle_ptid = as.factor(particle_ptid)) %>%
    group_by(particle_ptid) %>%
    arrange(date, .by_group = TRUE) %>%
    mutate(
      next_par = lead(particle_par),
      mid_par  = (particle_par + next_par) / 2,
      next_c   = lead(particle_c),
      mid_c    = (particle_c + next_c) / 2
    ) %>%
    ungroup()
  
  start_points <- df_trajectories %>%
    group_by(particle_ptid) %>%
    slice_head(n = 1) %>%
    ungroup()
  
  end_points <- df_trajectories %>%
    group_by(particle_ptid) %>%
    slice_tail(n = 1) %>%
    ungroup()
  
  ggplot(df_trajectories, aes(x = particle_par, y = particle_c, color = particle_ptid, group = particle_ptid)) +
    geom_segment(aes(xend = next_par, yend = next_c), linewidth = 0.5, na.rm = TRUE) +
    geom_segment(aes(xend = mid_par, yend = mid_c), arrow = arrow(length = unit(0.12, "cm"), type = "closed"), linewidth = 0.5, na.rm = TRUE) +
    geom_point(data = start_points, aes(x = particle_par, y = particle_c), fill = "white", shape = 21, size = 2) +
    geom_point(data = end_points, aes(x = particle_par, y = particle_c), shape = 16, size = 2) +
    labs(
      title = title,
      x = "local PAR (W/m²)",
      y = "C (pmol/cell)"
    ) +
    theme_minimal(base_size = baseSize) +
    theme(legend.position = "none")
}

plot_frp_vs_carbon <- function(df, title = "") {
  df_trajectories <- df %>%
    mutate(particle_ptid = as.factor(particle_ptid)) %>%
    group_by(particle_ptid) %>%
    arrange(date, .by_group = TRUE) %>%
    mutate(
      next_frp = lead(particle_frp),
      mid_frp  = (particle_frp + next_frp) / 2,
      next_c   = lead(particle_c),
      mid_c    = (particle_c + next_c) / 2
    ) %>%
    ungroup()
  
  start_points <- df_trajectories %>%
    group_by(particle_ptid) %>%
    slice_head(n = 1) %>%
    ungroup()
  
  end_points <- df_trajectories %>%
    group_by(particle_ptid) %>%
    slice_tail(n = 1) %>%
    ungroup()
  
  ggplot(df_trajectories, aes(x = particle_frp, y = particle_c, color = particle_ptid, group = particle_ptid)) +
    geom_segment(aes(xend = next_frp, yend = next_c), linewidth = 0.5, na.rm = TRUE) +
    geom_segment(aes(xend = mid_frp, yend = mid_c), arrow = arrow(length = unit(0.12, "cm"), type = "closed"), linewidth = 0.5, na.rm = TRUE) +
    geom_point(data = start_points, aes(x = particle_frp, y = particle_c), fill = "white", shape = 21, size = 2) +
    geom_point(data = end_points, aes(x = particle_frp, y = particle_c), shape = 16, size = 2) +
    labs(
      title = title,
      x = expression("local FRP (" * mu * "mol/L)"),
      y = "C (pmol/cell)"
    ) +
    theme_minimal(base_size = baseSize) +
    theme(legend.position = "none")
}

plot_carbon_vs_vvel <- function(df, title = "") {
  df_trajectories <- df %>%
    mutate(particle_ptid = as.factor(particle_ptid)) %>%
    group_by(particle_ptid) %>%
    arrange(date, .by_group = TRUE) %>%
    mutate(
      next_c    = lead(particle_c),
      mid_c     = (particle_c + next_c) / 2,
      next_vvel = lead(particle_vvel),
      mid_vvel  = (particle_vvel + next_vvel) / 2
    ) %>%
    ungroup()
  
  start_points <- df_trajectories %>%
    group_by(particle_ptid) %>%
    slice_head(n = 1) %>%
    ungroup()
  
  end_points <- df_trajectories %>%
    group_by(particle_ptid) %>%
    slice_tail(n = 1) %>%
    ungroup()
  
  ggplot(df_trajectories, aes(x = particle_c, y = particle_vvel, color = particle_ptid, group = particle_ptid)) +
    geom_segment(aes(xend = next_c, yend = next_vvel), linewidth = 0.5, na.rm = TRUE) +
    geom_segment(aes(xend = mid_c, yend = mid_vvel), arrow = arrow(length = unit(0.12, "cm"), type = "closed"), linewidth = 0.5, na.rm = TRUE) +
    geom_point(data = start_points, aes(x = particle_c, y = particle_vvel), fill = "white", shape = 21, size = 2) +
    geom_point(data = end_points, aes(x = particle_c, y = particle_vvel), shape = 16, size = 2) +
    labs(
      title = title,
      x = "C (pmol/cell)",
      y = "VVEL (m/day)"
    ) +
    theme_minimal(base_size = baseSize) +
    theme(legend.position = "none")
}

# color palette: adapted from 24-color palette here:
# https://mk.bcgsc.ca/colorblind/palettes.mhtml#24-color-palette-for-colorbliness

# Main palette (cool greens, blues, teals)
cb_main <- c(
  "#003D30", "#005745", "#00735C", "#009175", "#00AF8E", "#00CBA7", "#00EBC1", "#86FFDE",
  "#00306F", "#00489E", "#005FCC", "#0079FA", "#009FFA", "#00C2F9", "#00E5F8", "#7CFFFA",
  "#004002", "#005A01", "#007702", "#009503", "#00B408", "#00D302", "#00F407", "#AFFF2A"
)

# Alt palette (warm pinks, purples, reds, yellows)
cb_alt <- c(
  "#5A0A33", "#810D49", "#AB0D61", "#D80D7B", "#FF2E95", "#FF78AD", "#FFACC6", "#FFD7E1",
  "#460B70", "#6B069F", "#8E06CD", "#B40AFC", "#ED0DFD", "#FF66FD", "#FFA3FC", "#FFD5FD",
  "#5F0914", "#86081C", "#B20725", "#DE0D2E", "#FF4235", "#FF8735", "#FFB935", "#FFE239"
)

# Interleaved paired palette (1-main, 1-alt, 2-main, 2-alt...)
cb_paired <- as.vector(rbind(cb_main, cb_alt))

# Time range for simulation output
sim_start_str <- '2013-07-02 12:00:00'
sim_end_str <- '2016-12-31 23:00:00'

sim_times_hr_df <- data.frame("DateTime" = seq(as.POSIXct(sim_start_str, tz = "UTC"), 
                                            as.POSIXct(sim_end_str, tz = "UTC"), 
                                            by = "hour"))

hourly_nc_file <- "./sims/sim_main_hourly/output/output.nc"
nc <- ncdf4::nc_open(hourly_nc_file)

# Get particles for target dates
particles_winter <- get_particle_data(sim_times_hr_df, nc, 
                                      target_dates = c("2015-01-01"))
particles_summer <- get_particle_data(sim_times_hr_df, nc, 
                                      target_dates = c("2015-07-01"))

# Filter for IDs that appear in all unique dates
particles_winter_cyano <- particles_winter %>%
  filter(particle_grp == 3) %>%
  group_by(particle_ptid) %>%
  filter(n_distinct(date) == n_distinct(particles_winter$date)) %>%
  ungroup()
particles_summer_cyano <- particles_summer %>%
  group_by(particle_ptid) %>%
  filter(n_distinct(date) == n_distinct(particles_summer$date)) %>%
  filter(particle_grp == 3) %>%
  ungroup()

# Identify particles that divide
divided_ptids_summer <- particles_summer_cyano %>%
  arrange(particle_ptid, date) %>%
  group_by(particle_ptid) %>%
  mutate(c_ratio = particle_c / lag(particle_c)) %>%
  filter(c_ratio >= 0.40 & c_ratio <= 0.60) %>%
  pull(particle_ptid) %>%
  unique()
divided_ptids_winter <- particles_winter_cyano %>%
  arrange(particle_ptid, date) %>%
  group_by(particle_ptid) %>%
  mutate(c_ratio = particle_c / lag(particle_c)) %>%
  filter(c_ratio >= 0.40 & c_ratio <= 0.60) %>%
  pull(particle_ptid) %>%
  unique()

## Final figure for paper ----

set.seed(1234)

# Filter out divided particles and sample 50 IDs per season
summer_ids_50 <- particles_summer_cyano %>%
  filter(!particle_ptid %in% divided_ptids_summer) %>%
  pull(particle_ptid) %>%
  unique() %>%
  sample(50)

winter_ids_50 <- particles_winter_cyano %>%
  filter(!particle_ptid %in% divided_ptids_winter) %>%
  pull(particle_ptid) %>%
  unique() %>%
  sample(50)

# Filter datasets using the sampled IDs
particles_summer_50 <- particles_summer_cyano %>%
  filter(particle_ptid %in% summer_ids_50)
particles_winter_50 <- particles_winter_cyano %>%
  filter(particle_ptid %in% winter_ids_50)

# Calculate shared ranges across both seasonal 50-particle subsets
combined_50 <- bind_rows(particles_summer_50, particles_winter_50)

par_lim  <- range(combined_50$particle_par, na.rm = TRUE)
frp_lim  <- range(combined_50$particle_frp, na.rm = TRUE)
c_lim    <- range(combined_50$particle_c, na.rm = TRUE)
vvel_lim <- range(combined_50$particle_vvel, na.rm = TRUE)

# Generate plots with standardized axis limits

p_summer_50_light <- particles_summer_50 %>%
  plot_light_vs_carbon(title = "(d)") +
  coord_cartesian(xlim = par_lim, ylim = c_lim) +
  scale_color_manual(values = rep(cb_paired, times = 2))
p_winter_50_light <- particles_winter_50 %>%
  plot_light_vs_carbon(title = "(a)") +
  coord_cartesian(xlim = par_lim, ylim = c_lim) +
  scale_color_manual(values = rep(cb_paired, times = 2))

p_summer_50_frp <- particles_summer_50 %>%
  plot_frp_vs_carbon(title = "(e)") +
  coord_cartesian(xlim = frp_lim, ylim = c_lim) +
  scale_color_manual(values = rep(cb_paired, times = 2))
p_winter_50_frp <- particles_winter_50 %>%
  plot_frp_vs_carbon(title = "(b)") +
  coord_cartesian(xlim = frp_lim, ylim = c_lim) +
  scale_color_manual(values = rep(cb_paired, times = 2))

p_summer_50_vvel <- particles_summer_50 %>%
  plot_carbon_vs_vvel(title = "(f)") +
  coord_cartesian(xlim = c_lim, ylim = vvel_lim) +
  scale_color_manual(values = rep(cb_paired, times = 2))
p_winter_50_vvel <- particles_winter_50 %>%
  plot_carbon_vs_vvel(title = "(c)") +
  coord_cartesian(xlim = c_lim, ylim = vvel_lim) +
  scale_color_manual(values = rep(cb_paired, times = 2))

(p_winter_50_light | p_winter_50_frp | p_winter_50_vvel) /
  (p_summer_50_light | p_summer_50_frp | p_summer_50_vvel)

make_row_label <- function(text) {
  ggplot() +
    annotate("text", x = 1, y = 1, label = text, angle = -90, fontface = "bold", size = 4) +
    theme_void()
}

row_winter <- (p_winter_50_light | p_winter_50_frp | p_winter_50_vvel | make_row_label("winter")) + 
  plot_layout(widths = c(1, 1, 1, 0.05))

row_summer <- (p_summer_50_light | p_summer_50_frp | p_summer_50_vvel | make_row_label("summer")) + 
  plot_layout(widths = c(1, 1, 1, 0.05))

fig_8 <- row_winter / row_summer

make_row_label <- function(text) {
  ggplot() +
    annotate("text", x = 1, y = 1, label = text, angle = -90, fontface = "plain", size = 4) +
    theme_void() +
    theme(plot.margin = margin(0, 0, 0, 0))
}

row_winter <- (p_winter_50_light | p_winter_50_frp | p_winter_50_vvel | make_row_label("winter")) + 
  plot_layout(widths = c(1, 1, 1, 0.1))

row_summer <- (p_summer_50_light | p_summer_50_frp | p_summer_50_vvel | make_row_label("summer")) + 
  plot_layout(widths = c(1, 1, 1, 0.1))

fig_8 <- row_winter / row_summer

fig_8

ggsave(filename = "figures/fig_8.pdf", plot = fig_8, width = 17, height = 11,
       units = "cm", dpi = 300)

# clean up space
rm(nc)
rm(p_summer_50_frp, p_summer_50_light, p_summer_50_vvel,
   p_winter_50_frp, p_winter_50_light, p_winter_50_vvel,
   row_summer, row_winter, fig_8)

# Figure 9 (data) --------------------------------------------------------------

combined_obs_path <- "sims/sim_main/data/combined_chla_obs.csv"

# I think Claude wrote this function
# GAHHHH data is just prepared for 2018 onward grrr
# Also, why does this even need to be a separate function????
load_combined_obs <- function(source_name) {
  if (!file.exists(combined_obs_path)) {
    warning("combined Chl-a obs file not found (", combined_obs_path,
            "); run combine_chla_obs.R first - skipping observed overlay")
    return(NULL)
  }
  d <- read.csv(combined_obs_path, stringsAsFactors = FALSE)
  d <- d[d$source == source_name & !is.na(d$chla_ugL), ]
  if (nrow(d) == 0) return(NULL)
  data.frame(datetime = as.POSIXct(d$date, tz = "UTC"), chla = d$chla_ugL,
             depth_m = (d$depth_lo_m + d$depth_hi_m) / 2)
}

fcr_obs <- load_combined_obs("VERA") %>%
  filter(datetime >= as.POSIXct(plt_start_str) & 
           datetime <= as.POSIXct(plt_end_str))
ctd_obs  <- load_combined_obs("CTD") %>%
  filter(datetime >= as.POSIXct(plt_start_str) & 
           datetime <= as.POSIXct(plt_end_str))
filt_obs <- load_combined_obs("Filtered") %>%
  filter(datetime >= as.POSIXct(plt_start_str) & 
           datetime <= as.POSIXct(plt_end_str))


foo <- particle_data %>% filter(particle_height >= (7.3) &
                                  particle_height <= 8.3)

# Round Height to 1 decimal place for exact equality matching
vol_top <- reservoir_curve$CumVol_Trapezoidal[round(reservoir_curve$Height, 
                                                        1) == 8.3]
vol_bottom  <- reservoir_curve$CumVol_Trapezoidal[round(reservoir_curve$Height, 
                                                        1) == 7.4]

top2_vol_m3 <- vol_top - vol_bottom

chl_summary <- foo %>%
  group_by(date) %>%
  summarise(
    total_chl_pg = sum(particle_chl * particle_num, na.rm = TRUE),
    conc_chl_pg_m3 = total_chl_pg / top2_vol_m3,
    conc_chl_ug_L = conc_chl_pg_m3 / 1e9,
    .groups = "drop"
  )


chl_summary_long <- foo %>%
  group_by(date, particle_grp) %>%
  summarise(
    conc_chl_ug_L = (sum(particle_chl * particle_num, 
                         na.rm = TRUE) / top2_vol_m3) / 1e9,
    .groups = "drop"
  )

chl_summary_long <- chl_summary_long %>%
  # Ensure particle_grp is character so it can hold the string "Total"
  mutate(particle_grp = as.character(particle_grp)) %>%
  bind_rows(
    chl_summary_long %>%
      group_by(date) %>%
      summarise(
        particle_grp = "Total",
        conc_chl_ug_L = sum(conc_chl_ug_L, na.rm = TRUE),
        .groups = "drop"
      )
  ) %>%
  arrange(date, particle_grp)


## Full figure ----

fig_9 <- ggplot(chl_summary_long, aes(x = date, y = conc_chl_ug_L)) +

  geom_line(aes(color = factor(particle_grp), linetype = factor(particle_grp)),
            linewidth = 0.8) +
  geom_point(data = ctd_obs, aes(x = datetime, y = chla, shape = "Profiler (1.5m)")) +
  geom_point(data = filt_obs, aes(x = datetime, y = chla, shape = "Filtered (1.6m)")) +
  
  # Legend 1a: Colors for models (Order = 1)
  scale_color_manual(
    name = "modeled (1-2m)",
    values = c("1" = "#2ca02c", "2" = "#1f77b4", "3" = "#9467bd", "Total" = "darkgrey"),
    labels = c("1" = "greens", "2" = "diatoms", "3" = "cyanobacteria",
               "Total" = "total"), guide = guide_legend(order = 1)) +
  
  # Legend 1b: Linetypes for models (Order = 1 to merge with color)
  scale_linetype_manual(
    name = "modeled (1-2m)",
    values = c("1" = "solid", "2" = "solid", "3" = "solid", "Total" = "dotted"),
    labels = c("1" = "greens", "2" = "diatoms", "3" = "cyanobacteria", "Total" = "total"),
    guide = guide_legend(order = 1)
  ) +
  
  # Legend 2: Point shapes for data (Order = 2)
  scale_shape_manual(
    name = "observed",
    values = c("Profiler (1.5m)" = 16, "Filtered (1.6m)" = 1),
    guide = guide_legend(order = 2)
  ) +
  
  scale_y_continuous(name = expression(paste("chlorophyll a (", mu, "g/L)"))) +
  labs(title = "", x = "Date (month)") +
  scale_x_date_monthly() +
  theme_minimal(base_size = baseSize) +
  theme(
    # Move legend inside top-left corner
    legend.position = c(0.02, 0.98),
    legend.justification = c("left", "top"),
    legend.background = element_rect(fill = alpha("white", 0.6), color = NA),
    
    # Compress vertical spacing
    legend.key.height = unit(0.35, "cm"), 
    legend.spacing.y = unit(0.00, "cm"), 
    legend.key.spacing.y = unit(0, "pt"),
    legend.box.spacing = unit(0.1, "cm"), 
    legend.margin = margin(t = 2, r = 4, b = 2, l = 2)
    #legend.margin = margin(0, 0, 0, 0)
  )

fig_9

# save figure
ggsave(filename = "figures/fig_9.pdf", plot = fig_9, width = 14, height = 7, 
       units = "cm", dpi = 300)

# Supp Fig 1 (group heat maps) -------------------------------------------------

calc_all_concentrations_grp <- function(df_particles, df_volume, bin_width = NULL, 
                                        output_format = "long") {
  # 1. Sort bathymetry data
  df_vol <- df_volume[order(df_volume$Height), ]
  
  # 2. Define height layers and layer volumes
  if (!is.null(bin_width)) {
    max_h <- max(df_vol$Height)
    breaks <- seq(0, max_h, by = bin_width)
    if (tail(breaks, 1) < max_h) breaks <- c(breaks, max_h)
    
    # Interpolate cumulative trapezoidal volume at regular breaks
    cum_vol_interp <- approx(x = df_vol$Height, y = df_vol$CumVol_Trapezoidal, 
                             xout = breaks, rule = 2)$y
    
    layers <- data.frame(
      h_lower = breaks[-length(breaks)],
      h_upper = breaks[-1],
      cum_vol_lower = cum_vol_interp[-length(cum_vol_interp)],
      cum_vol_upper = cum_vol_interp[-1]
    )
  } else {
    # Use original bathymetry table height steps
    layers <- data.frame(
      h_lower = head(df_vol$Height, -1),
      h_upper = tail(df_vol$Height, -1),
      cum_vol_lower = head(df_vol$CumVol_Trapezoidal, -1),
      cum_vol_upper = tail(df_vol$CumVol_Trapezoidal, -1)
    )
  }
  
  # Calculate layer volume in m3 and convert to mL (1 m3 = 1e6 mL)
  layers$layer_vol_m3 <- layers$cum_vol_upper - layers$cum_vol_lower
  layers$layer_vol_ml <- layers$layer_vol_m3 * 1e6
  layers$height_mid   <- (layers$h_lower + layers$h_upper) / 2
  layers$height_label <- sprintf("%.2f - %.2f m", layers$h_lower, layers$h_upper)
  
  # 3. Bin particles by height
  all_breaks <- unique(c(layers$h_lower[1], layers$h_upper))
  
  df_particles$height_bin <- cut(
    df_particles$particle_height, 
    breaks = all_breaks, 
    include.lowest = TRUE, 
    labels = layers$height_label
  )
  
  # 4. Aggregate particle totals by group and calculate concentrations
  grid_long <- df_particles %>%
    filter(!is.na(height_bin)) %>%
    group_by(date, particle_grp, height_bin) %>%
    summarise(
      total_cells  = sum(particle_num, na.rm = TRUE),
      total_carbon = sum(particle_c * particle_num, na.rm = TRUE),
      total_chl    = sum(particle_chl * particle_num, na.rm = TRUE),
      total_n      = sum(particle_n * particle_num, na.rm = TRUE),
      total_pho    = sum(particle_pho * particle_num, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    complete(
      date, particle_grp, height_bin, 
      fill = list(
        total_cells = 0, total_carbon = 0, 
        total_chl = 0, total_n = 0, total_pho = 0
      )
    ) %>%
    left_join(layers, by = c("height_bin" = "height_label")) %>%
    mutate(
      conc_cells_per_ml    = total_cells / layer_vol_ml,
      conc_uM_carbon_per_L = (total_carbon / layer_vol_ml) * 0.001,
      conc_chl_per_ml      = total_chl / layer_vol_ml,
      conc_uM_n_per_L      = (total_n / layer_vol_ml) * 0.001,
      conc_uM_pho_per_L    = (total_pho / layer_vol_ml) * 0.001
    ) %>%
    select(
      date, particle_grp, height_bin, height_mid, h_lower, h_upper, layer_vol_m3, layer_vol_ml,
      total_cells, total_carbon, total_chl, total_n, total_pho,
      conc_cells_per_ml, conc_uM_carbon_per_L, conc_chl_per_ml, conc_uM_n_per_L, conc_uM_pho_per_L
    )
  
  # 5. Return in requested format
  if (output_format == "wide") {
    conc_cols <- c("conc_cells_per_ml", "conc_uM_carbon_per_L", "conc_chl_per_ml", "conc_uM_n_per_L", "conc_uM_pho_per_L")
    return(
      grid_long %>% 
        pivot_wider(
          id_cols = c(date, particle_grp), 
          names_from = height_bin, 
          values_from = all_of(conc_cols), 
          values_fill = 0
        )
    )
  }
  
  return(grid_long)
}

particle_conc_grps <- calc_all_concentrations_grp(particle_data, reservoir_curve, 
                                                  bin_width = 0.2, 
                                                  output_format = "long") %>%
  mutate(date = as.Date(date)) %>%
  filter(h_lower > (1))  # Filter out bottommost layers




# Get distinct particle groups (taking the first 3)
groups <- unique(particle_conc_grps$particle_grp)[1:3]
panel_labels <- c("(a)", "(b)", "(c)")

make_grp_heatmap <- function(grp_name, custom_title) {
  df_sub <- particle_conc_grps %>% 
    filter(particle_grp == grp_name)
  
  # Return NULL with warning if group name doesn't match data
  if (nrow(df_sub) == 0) {
    warning(paste("No data found for group:", grp_name))
    return(NULL)
  }
  
  ggplot(df_sub) +
    geom_rect(aes(xmin = date - 0.5, xmax = date + 0.5, 
                  ymin = 9.3 - h_upper, ymax = 9.3 - h_lower, 
                  fill = conc_cells_per_ml / 1000)) +
    scale_x_date_monthly() +
    scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
    scale_fill_viridis_c(
      name = NULL, 
      na.value = "pink", 
      option = "turbo",
      guide = guide_colorbar(barwidth = unit(0.25, "cm"), barheight = unit(3, "cm"))
    ) +
    labs(
      x = "Time (month)", 
      y = "Depth (m)", 
      title = custom_title # Directly use custom title string
    ) +
    theme_minimal(base_size = baseSize) +
    theme(
      legend.box.spacing = unit(0.05, "cm"), 
      legend.ticks = element_blank(),
      legend.axis.line = element_blank()
    ) +
    annotate(
      "text", 
      x = min(df_sub$date, na.rm = TRUE), y = 0.8,
      label = expression(10^3 ~ "cells / mL"), 
      hjust = 0, vjust = 0, color = "white"
    )
}

# Pull actual group keys from data to prevent typos
groups <- unique(particle_conc_grps$particle_grp)[1:3]

# Supply any custom titles you want
custom_titles <- c(
  "(a) greens",
  "(b) diatoms",
  "(c) cyanobacteria"
)

# Generate plots
heat_maps <- map2(groups, custom_titles, make_grp_heatmap)

### Here ---

# Pull actual group keys from data
groups <- unique(particle_conc_grps$particle_grp)[1:3]

# 1. Calculate global fill range (min and max) across the 3 selected groups
fill_limits <- range(
  particle_conc_grps$conc_cells_per_ml[particle_conc_grps$particle_grp %in% groups] / 1000,
  na.rm = TRUE
)

make_grp_heatmap <- function(grp_name, custom_title, fill_lims = fill_limits) {
  df_sub <- particle_conc_grps %>% 
    filter(particle_grp == grp_name)
  
  if (nrow(df_sub) == 0) {
    warning(paste("No data found for group:", grp_name))
    return(NULL)
  }
  
  ggplot(df_sub) +
    geom_rect(aes(xmin = date - 0.5, xmax = date + 0.5, 
                  ymin = 9.3 - h_upper, ymax = 9.3 - h_lower, 
                  fill = conc_cells_per_ml / 1000)) +
    scale_x_date_monthly() +
    scale_y_reverse(expand = c(0, 0), limits = c(8.3, 0)) +
    scale_fill_viridis_c(
      name = NULL, 
      na.value = "pink", 
      option = "turbo",
      limits = fill_lims, # 2. Set shared color scale limits
      guide = guide_colorbar(barwidth = unit(0.25, "cm"), barheight = unit(3, "cm"))
    ) +
    labs(
      x = "Time (month)", 
      y = "Depth (m)", 
      title = custom_title
    ) +
    theme_minimal(base_size = baseSize) +
    theme(
      legend.box.spacing = unit(0.05, "cm"), 
      legend.ticks = element_blank(),
      legend.axis.line = element_blank()
    ) +
    annotate(
      "text", 
      x = min(df_sub$date, na.rm = TRUE), y = 0.8,
      label = expression(10^3 ~ "cells / mL"), 
      hjust = 0, vjust = 0, color = "white"
    )
}

# Supply custom titles
custom_titles <- c(
  "(a) greens",
  "(b) diatoms",
  "(c) cyanobacteria"
)

# Generate plots with shared scale
heat_maps <- map2(groups, custom_titles, make_grp_heatmap)


p1 <- heat_maps[[1]]
p2 <- heat_maps[[2]]
p3 <- heat_maps[[3]]

suppFig_1 <- p1 / p2 / p3

suppFig_1

ggsave(filename = "figures/suppFig_1.pdf", plot = suppFig_1, width = 8.3, height = 14, 
       units = "cm", dpi = 300)
ggsave(filename = "figures/suppFig_1.png", plot = suppFig_1, width = 8.3, height = 14, 
       units = "cm", dpi = 300)

# Supp Fig 2 (trait variability) -----------------------------------------------

# # Helper function for weighted standard deviation
weighted_sd <- function(x, w, na.rm = TRUE) {
  if (na.rm) {
    keep <- !is.na(x) & !is.na(w)
    x <- x[keep]
    w <- w[keep]
  }
  wm <- weighted.mean(x, w)
  sqrt(sum(w * (x - wm)^2) / (sum(w) - 1))
}

# Group and aggregate explicitly
trait_summaries <- particle_data %>%
  group_by(date, particle_grp) %>%
  summarise(
    # particle_cdiv
    mean_cdiv = weighted.mean(particle_cdiv, particle_num, na.rm = TRUE),
    sd_cdiv = weighted_sd(particle_cdiv, particle_num, na.rm = TRUE),
    
    # particle_lnalphachl
    mean_lnalphachl  = weighted.mean(particle_lnalphachl, particle_num, na.rm = TRUE),
    sd_lnalphachl = weighted_sd(particle_lnalphachl, particle_num, na.rm = TRUE),
    
    # particle_topt
    mean_topt = weighted.mean(particle_topt, particle_num, na.rm = TRUE),
    sd_topt = weighted_sd(particle_topt, particle_num, na.rm = TRUE),
    
    .groups = "drop"
  )

# Reshape data
trait_long <- trait_summaries %>%
  mutate(date = as.Date(date)) %>%
  pivot_longer(
    cols = -c(date, particle_grp),
    names_to = c(".value", "trait"),
    names_pattern = "(mean|sd)_(.*)"
  )

# Define palette
particle_colors <- c(
  "greens"  = "#2ca02c",
  "diatoms"    = "#1f77b4",
  "cyanobacteria" = "#9467bd",
  "total"   = "#333333"
)

# 1. Clean data
trait_long_clean <- trait_long %>%
  mutate(
    particle_grp = case_match(
      particle_grp,
      1 ~ "greens", 2 ~ "cold", 3 ~ "cyanobacteria",
      .default = as.character(particle_grp)
    )
  )

# 2. Build tag mapping
facet_tags <- trait_long_clean %>%
  distinct(trait, particle_grp) %>%
  arrange(trait, particle_grp) %>%
  mutate(tag = paste0("(", letters[1:n()], ")"))

# 3. Plot
ggplot(trait_long_clean, aes(x = date, y = mean, color = particle_grp, fill = particle_grp)) +
  geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd), alpha = 0.25, color = NA) +
  geom_line(linewidth = 0.8) +
  geom_text(
    data = facet_tags,
    aes(x = -Inf, y = Inf, label = tag),
    hjust = -0.3, 
    vjust = 1.2,  # Decreased vjust to shift tags higher up
    fontface = "bold", 
    inherit.aes = FALSE
  ) +
  facet_grid(
    trait ~ particle_grp, 
    scales = "free_y", 
    switch = "y"  # Moves row labels (cdiv, lnalphachl, topt) to the left side
  ) +
  scale_color_manual(values = particle_colors) +
  scale_fill_manual(values = particle_colors) +
  scale_x_date_monthly() +
  theme_minimal() +
  theme(
    legend.position = "none",     # Removes legend
    strip.placement = "outside"
  ) +
  labs(
    x = "Date",
    y = NULL
  )


## Same but including spinup ------------

particle_data_all <- get_particle_data(sim_times_df, nc)

# Group and aggregate explicitly (keeping date as requested)
trait_summaries <- particle_data_all %>%
  group_by(date, particle_grp) %>%
  summarise(
    # particle_cdiv
    mean_cdiv = weighted.mean(particle_cdiv, particle_num, na.rm = TRUE),
    sd_cdiv = weighted_sd(particle_cdiv, particle_num, na.rm = TRUE),
    
    # particle_lnalphachl
    mean_lnalphachl  = weighted.mean(particle_lnalphachl, particle_num, na.rm = TRUE),
    sd_lnalphachl = weighted_sd(particle_lnalphachl, particle_num, na.rm = TRUE),
    
    # particle_topt
    mean_topt = weighted.mean(particle_topt, particle_num, na.rm = TRUE),
    sd_topt = weighted_sd(particle_topt, particle_num, na.rm = TRUE),
    
    .groups = "drop"
  )

# Reshape data and convert date to simulation day
trait_long <- trait_summaries %>%
  mutate(
    date = as.Date(date),
    sim_day = as.numeric(date - min(date)) + 1  # Converts date to numeric simulation day (Day 1, 2, 3...)
  ) %>%
  pivot_longer(
    cols = -c(date, sim_day, particle_grp),
    names_to = c(".value", "trait"),
    names_pattern = "(mean|sd)_(.*)"
  )

# Define palette
particle_colors <- c(
  "greens"  = "#2ca02c",
  "diatoms"    = "#1f77b4",
  "cyanobacteria" = "#9467bd",
  "total"   = "#333333"
)

# 1. Clean data
trait_long_clean <- trait_long %>%
  mutate(
    particle_grp = case_match(
      particle_grp,
      1 ~ "greens", 2 ~ "diatoms", 3 ~ "cyanobacteria",
      .default = as.character(particle_grp)
    )
  )

# 2. Build tag mapping
facet_tags <- trait_long_clean %>%
  distinct(trait, particle_grp) %>%
  arrange(trait, particle_grp) %>%
  mutate(tag = paste0("(", letters[1:n()], ")"))

# 3. Plot (using sim_day on the x-axis)
ggplot(trait_long_clean, aes(x = sim_day, y = mean, color = particle_grp, fill = particle_grp)) +
  geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd), alpha = 0.25, color = NA) +
  geom_line(linewidth = 0.8) +
  geom_text(
    data = facet_tags,
    aes(x = -Inf, y = Inf, label = tag),
    hjust = -0.3, 
    vjust = 1.2,  
    fontface = "bold", 
    inherit.aes = FALSE
  ) +
  facet_grid(
    trait ~ particle_grp, 
    scales = "free_y", 
    switch = "y"  
  ) +
  scale_color_manual(values = particle_colors) +
  scale_fill_manual(values = particle_colors) +
  scale_x_continuous() +
  theme_minimal() +
  theme(
    legend.position = "none",     
    strip.placement = "outside"
  ) +
  labs(
    x = "Simulation Day",
    y = NULL
  )

## Same but reordered columns ----------------------

particle_data_all <- get_particle_data(sim_times_df, nc)

# Group and aggregate explicitly (keeping date as requested)
trait_summaries <- particle_data_all %>%
  group_by(date, particle_grp) %>%
  summarise(
    # particle_cdiv
    mean_cdiv = weighted.mean(particle_cdiv, particle_num, na.rm = TRUE),
    sd_cdiv = weighted_sd(particle_cdiv, particle_num, na.rm = TRUE),
    
    # particle_lnalphachl
    mean_lnalphachl  = weighted.mean(particle_lnalphachl, particle_num, na.rm = TRUE),
    sd_lnalphachl = weighted_sd(particle_lnalphachl, particle_num, na.rm = TRUE),
    
    # particle_topt
    mean_topt = weighted.mean(particle_topt, particle_num, na.rm = TRUE),
    sd_topt = weighted_sd(particle_topt, particle_num, na.rm = TRUE),
    
    .groups = "drop"
  )

# Reshape data and convert date to simulation day
trait_long <- trait_summaries %>%
  mutate(
    date = as.Date(date),
    sim_day = as.numeric(date - min(date)) + 1  # Converts date to numeric simulation day (Day 1, 2, 3...)
  ) %>%
  pivot_longer(
    cols = -c(date, sim_day, particle_grp),
    names_to = c(".value", "trait"),
    names_pattern = "(mean|sd)_(.*)"
  )

# Define palette
particle_colors <- c(
  "greens"        = "#2ca02c",
  "diatoms"       = "#1f77b4",
  "cyanobacteria" = "#9467bd",
  "total"         = "#333333"
)

# 1. Clean data and set factor levels for desired column order
trait_long_clean <- trait_long %>%
  mutate(
    particle_grp = case_match(
      particle_grp,
      1 ~ "greens", 2 ~ "diatoms", 3 ~ "cyanobacteria",
      .default = as.character(particle_grp)
    ),
    particle_grp = factor(particle_grp, levels = c("greens", "diatoms", "cyanobacteria", "total"))
  )

# 2. Build tag mapping (arrange respects the factor levels automatically)
facet_tags <- trait_long_clean %>%
  distinct(trait, particle_grp) %>%
  arrange(trait, particle_grp) %>%
  mutate(tag = paste0("(", letters[1:n()], ")"))

# 3. Plot (using sim_day on the x-axis)
suppFig_2 <- ggplot(trait_long_clean, aes(x = sim_day, y = mean, color = particle_grp, fill = particle_grp)) +
  geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd), alpha = 0.25, color = NA) +
  geom_line(linewidth = 0.8) +
  geom_text(
    data = facet_tags,
    aes(x = -Inf, y = Inf, label = tag),
    hjust = -0.3, 
    vjust = 1.2,  
    fontface = "bold", 
    inherit.aes = FALSE
  ) +
  facet_grid(
    trait ~ particle_grp, 
    scales = "free_y", 
    switch = "y"  
  ) +
  scale_color_manual(values = particle_colors) +
  scale_fill_manual(values = particle_colors) +
  scale_x_continuous() +
  theme_minimal(base_size = baseSize) +
  theme(
    legend.position = "none",     
    strip.placement = "outside"
  ) +
  labs(
    x = "Simulation Day",
    y = NULL
  )

suppFig_2

ggsave(filename = "figures/suppFig_2.pdf", plot = suppFig_2, width = 14, height = 10, 
       units = "cm", dpi = 300)

# End --------------------------------------------------------------------------
