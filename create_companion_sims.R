#!/usr/bin/env Rscript

script_args <- commandArgs(trailingOnly = FALSE)
script_file_arg <- grep("^--file=", script_args, value = TRUE)
if (length(script_file_arg) != 1L) {
  stop("Could not determine the path to this script.")
}

script_dir <- dirname(normalizePath(sub("^--file=", "", script_file_arg)))
sim_main_dir <- file.path(script_dir, "sim_main")

if (!dir.exists(sim_main_dir)) {
  stop("Source simulation directory does not exist: ", sim_main_dir)
}

glm_nml <- file.path(sim_main_dir, "glm4.nml")
if (!file.exists(glm_nml)) {
  stop("Source configuration file does not exist: ", glm_nml)
}

copy_sim <- function(source_dir, dest_dir, dest_name) {
  
  dir.create(dest_dir, recursive = TRUE)
  paths <- list.files(
    source_dir,
    all.files = TRUE,
    full.names = TRUE,
    recursive = TRUE,
    include.dirs = TRUE,
    no.. = TRUE
  )
  relative_paths <- substring(paths, nchar(source_dir) + 2L)
  
  for (i in seq_along(paths)) {
    source_path <- paths[i]
    destination_path <- file.path(dest_dir, relative_paths[i])
    
    if (dir.exists(source_path)) {
      if (!dir.create(destination_path, recursive = TRUE, showWarnings = FALSE) &&
          !dir.exists(destination_path)) {
        stop("Could not create directory: ", destination_path)
      }
    } else if (!file.copy(
      source_path,
      destination_path,
      overwrite = TRUE,
      copy.mode = TRUE,
      copy.date = TRUE
    )) {
      stop("Could not copy file: ", source_path)
    }
  }
  
  cat("Copied", dest_name, "to:", dest_dir, "\n")
}

# ===== sim_noParts =====
cat("\n", rep("=", 60), "\n", sep = "")
cat("Creating sim_noParts...\n")
cat(rep("=", 60), "\n\n")

sim_no_parts_dir <- file.path(script_dir, "sim_noParts")
copy_sim(sim_main_dir, sim_no_parts_dir, "sim_noParts")

target_nml <- file.path(sim_no_parts_dir, "glm4.nml")
nml_lines <- readLines(target_nml, warn = FALSE)
settings <- c(
  ptm_sw = ".false.",
  init_particle_num = "0",
  do_particle_bgc = ".false."
)

for (setting in names(settings)) {
  matches <- grep(
    paste0("^\\s*", setting, "\\s*="),
    nml_lines,
    perl = TRUE
  )
  if (length(matches) != 1L) {
    stop(
      "Expected exactly one active '", setting,
      "' assignment in ", target_nml,
      "; found ", length(matches), "."
    )
  }
  
  line <- nml_lines[matches]
  comment_start <- regexpr("!", line, fixed = TRUE)[1]
  comment <- if (comment_start > 0L) substring(line, comment_start) else ""
  assignment <- sub("=.*$", "=", line)
  nml_lines[matches] <- paste(
    assignment,
    settings[[setting]],
    comment
  )
}

writeLines(nml_lines, target_nml)
cat("✓ sim_noParts created with particles disabled\n")

# ===== sim_doubleKePhy =====
cat("\n", rep("=", 60), "\n", sep = "")
cat("Creating sim_doubleKePhy...\n")
cat(rep("=", 60), "\n\n")

sim_double_kphy_dir <- file.path(script_dir, "sim_doubleKePhy")
copy_sim(sim_main_dir, sim_double_kphy_dir, "sim_doubleKePhy")

# Modify api/aed_phyto_pars.csv to double KePHY values
pars_csv <- file.path(sim_double_kphy_dir, "api", "aed_phyto_pars.csv")

if (!file.exists(pars_csv)) {
  stop("aed_phyto_pars.csv not found in api directory: ", pars_csv)
}

csv_lines <- readLines(pars_csv, warn = FALSE)

kphy_match <- grep("^\\s*'KePHY'", csv_lines)
if (length(kphy_match) != 1L) {
  stop(
    "Expected exactly one 'KePHY' line in ", pars_csv,
    "; found ", length(kphy_match), "."
  )
}

kphy_line <- csv_lines[kphy_match]
kphy_values <- sub("^\\s*'KePHY'\\s*,", "", kphy_line)
value_strs <- strsplit(kphy_values, ",")[[1]]
value_strs <- trimws(value_strs)

# Tentatively changed to * 10
doubled_values <- as.numeric(value_strs) * 10
doubled_str <- paste(doubled_values, collapse = ", ")

csv_lines[kphy_match] <- paste0("'KePHY', ", doubled_str)

writeLines(csv_lines, pars_csv)

cat("✓ sim_doubleKePhy created with KePHY values doubled\n")
cat("  Original KePHY values: ", paste(value_strs, collapse = ", "), "\n")
cat("  Doubled KePHY values:  ", doubled_str, "\n")

cat("\n", rep("=", 60), "\n", sep = "")
cat("All companion simulations created successfully!\n")
