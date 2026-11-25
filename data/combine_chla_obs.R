# File name: combine_chla_obs.R
# Author: R.Q. Thomas; edits by S. Bogen
#
# Combines the two observed Chl-a data sources used for model evaluation
# (CTD fluorescence profiles and filtered/extracted Chl-a) into a single
# long-format CSV: one row per date x source x depth-range, ready for plotting 
# or joining against simulated output.
# Combined data are restricted to Reservoir=FCR, Site=50 where applicable, 
# filtered to simulation window () and averaged to one value per day when 
# multiple measurements exist.
# 
# Requirements: Prior to running, the user must download the data sources from
# the EDI web site. Creating an EDI account may be required in order to do so.
# In both cases, the user should select the "Full Data Package (Zip)" download
# button, unzip the downloaded folder, and place the full folder in the data/
# subdirectory.
#   - CTD:      https://doi.org/10.6073/pasta/96955da18a4bb1d01137837e73e79d5e
#               Chla_ugL at depth_m in [depth_lo_m, depth_hi_m], averaged per day.
#   - Filtered: https://doi.org/10.6073/pasta/6e20223ea2c07feba4dbf5934d8a5b75
#               Chla_ugL at depth_m in [depth_lo_m, depth_hi_m], averaged per day.
#
# Script execution: Run from the data/ directory (this script and all its 
# inputs/outputs are paths relative to data/, not the project root):
#   cd data && Rscript combine_chla_obs.R [depth_lo_m] [depth_hi_m] [out_path]
# Defaults: 1.0 2.0 combined_chla_obs.csv

# setup ------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
depth_lo_m <- if (length(args) >= 1) as.numeric(args[1]) else 1.0
depth_hi_m <- if (length(args) >= 2) as.numeric(args[2]) else 2.0
out_path   <- if (length(args) >= 3) args[3] else "combined_chla_obs.csv"

reservoir <- "FCR"
site_num  <- 50

# Fetch data from EDI

# data prep functions ----------------------------------------------------------

load_ctd <- function() {
  path <- "edi.200.16/ctd_2013_2025.csv"
  if (!file.exists(path)) { warning("CTD file not found: ", path); return(NULL) }
  d <- read.csv(path, stringsAsFactors = FALSE)
  d <- d[d$Reservoir == reservoir & d$Site == site_num &
         d$Depth_m >= depth_lo_m & d$Depth_m <= depth_hi_m &
         !is.na(d$Chla_ugL), ]
  if (nrow(d) == 0) return(NULL)
  d$date <- as.Date(d$DateTime)
  agg <- aggregate(Chla_ugL ~ date, data = d, FUN = mean)
  n   <- aggregate(Chla_ugL ~ date, data = d, FUN = length)
  data.frame(date = agg$date, source = "CTD", chla_ugL = agg$Chla_ugL,
             n_obs = n$Chla_ugL, depth_lo_m = depth_lo_m, depth_hi_m = depth_hi_m)
}

load_filt <- function() {
  path <- "edi.555.6/filt-chla_2014_2025.csv"
  if (!file.exists(path)) { warning("Filtered Chl-a file not found: ", path); 
    return(NULL) }
  d <- read.csv(path, stringsAsFactors = FALSE)
  d <- d[d$Reservoir == reservoir & d$Site == site_num &
         d$Depth_m >= depth_lo_m & d$Depth_m <= depth_hi_m &
         !is.na(d$Chla_ugL), ]
  if (nrow(d) == 0) return(NULL)
  d$date <- as.Date(d$DateTime)
  agg <- aggregate(Chla_ugL ~ date, data = d, FUN = mean)
  n   <- aggregate(Chla_ugL ~ date, data = d, FUN = length)
  data.frame(date = agg$date, source = "Filtered", chla_ugL = agg$Chla_ugL,
             n_obs = n$Chla_ugL, depth_lo_m = depth_lo_m, depth_hi_m = depth_hi_m)
}

# data prep --------------------------------------------------------------------

## get data ----
ctd_df  <- load_ctd()
filt_df <- load_filt()

## QA/QC ----

# 2015-04-16 CTD (chla_ugL ~26.3) is a known bad cast - an isolated high
# value with no supporting Filtered/VERA corroboration and no elevated
# readings on adjacent cast days (unlike the real multi-day bloom-like
# cluster around 2016-06-20/23/26/27, which is left in).

ctd_df <- ctd_df[!(ctd_df$date == as.Date("2015-04-16")), ]

## combine data ----

combined <- do.call(rbind, Filter(Negate(is.null), list(ctd_df, filt_df)))
if (is.null(combined) || nrow(combined) == 0) {
  stop("no observed Chl-a data found from any source")
}

combined <- combined[order(combined$source, combined$date), ]
rownames(combined) <- NULL

# save file --------------------------------------------------------------------

dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
write.csv(combined, out_path, row.names = FALSE)

cat(sprintf("wrote %s (%d rows)\n", out_path, nrow(combined)))
cat("rows by source:\n")
print(table(combined$source))
cat(sprintf("date range: %s to %s\n", min(combined$date), max(combined$date)))
