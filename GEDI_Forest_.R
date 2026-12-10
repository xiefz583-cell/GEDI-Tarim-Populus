library(data.table)
library(fst)
library(terra)
library(sf)
if (requireNamespace("bit64", quietly = TRUE)) loadNamespace("bit64")

config <- data.table(
  year = c(2019L, 2020L, 2021L, 2022L, 2024L, 2025L),
  gedi_path = rep("", 6),
  ndvi_path = rep("", 6)
)
slope_path <- ""
landuse_path <- ""
forest_class_field <- ""
forest_class_values <- c("")
output_dir <- ""
chunk_size <- 500000L

required_paths <- c(config$gedi_path, config$ndvi_path,
                    slope_path, landuse_path, output_dir)
if (anyNA(required_paths) || any(!nzchar(required_paths)) ||
    !nzchar(forest_class_field) || any(!nzchar(forest_class_values))) {
  stop("Fill in all paths and the forest-class configuration before running.")
}
inputs <- c(config$gedi_path, config$ndvi_path, slope_path, landuse_path)
if (any(!file.exists(inputs))) {
  stop("Missing input files: ", paste(inputs[!file.exists(inputs)], collapse = ", "))
}
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

sf::sf_use_s2(FALSE)
land <- st_read(landuse_path, quiet = TRUE)
if (is.na(st_crs(land))) stop("Land-cover CRS is missing.")
if (!forest_class_field %in% names(land)) stop("Forest-class field not found.")
forest <- land[as.character(land[[forest_class_field]]) %in%
                 as.character(forest_class_values), ]
forest <- st_make_valid(st_transform(forest, 4326))
if (nrow(forest) == 0L) stop("No forest polygons selected.")

read_single_raster <- function(path) {
  r <- terra::rast(path)
  if (terra::nlyr(r) != 1L || !nzchar(terra::crs(r))) {
    stop("Expected a single-band raster with a defined CRS.")
  }
  r
}
slope <- read_single_raster(slope_path)

extract_values <- function(r, d) {
  if (nrow(d) == 0L) return(numeric())
  p <- terra::vect(as.data.frame(d[, .(screen_lon, screen_lat)]),
                   geom = c("screen_lon", "screen_lat"), crs = "EPSG:4326")
  p <- terra::project(p, terra::crs(r))
  terra::extract(r, p, ID = FALSE)[[1L]]
}

pick_column <- function(cols, choices) {
  i <- match(tolower(choices), tolower(cols))
  i <- i[!is.na(i)]
  if (!length(i)) stop("Missing field: ", choices[1L])
  cols[i[1L]]
}
num <- function(x) suppressWarnings(as.numeric(as.character(x)))

filter_year <- function(cfg) {
  yr <- cfg$year
  ndvi <- read_single_raster(cfg$ndvi_path)
  meta <- metadata_fst(cfg$gedi_path)
  cols <- meta$columnNames
  field <- c(
    shot = pick_column(cols, c("shot_number")),
    lon = pick_column(cols, c("lon_lowestmode", "longitude", "lon")),
    lat = pick_column(cols, c("lat_lowestmode", "latitude", "lat")),
    time = pick_column(cols, c("delta_time")),
    quality = pick_column(cols, c("l2a_quality_flag", "quality_flag")),
    degrade = pick_column(cols, c("l2a_degrade_flag", "degrade_flag", "degradation_flag")),
    cover = pick_column(cols, c("cover")),
    rh98 = pick_column(cols, c("rh98", "rh_98", "rh098")),
    fhd = pick_column(cols, c("fhd_normal", "fhd"))
  )
  start_date <- as.Date(sprintf("%d-04-01", yr))
  end_date <- as.Date(sprintf("%d-09-30", yr))
  origin <- as.POSIXct("2018-01-01 00:00:00", tz = "UTC")
  steps <- c("input", "date", "coordinates", "forest", "quality",
             "cover", "rh98", "fhd", "slope", "ndvi")
  counts <- setNames(numeric(length(steps)), steps)
  parts <- list()
  if (meta$nrOfRows > 0) {
    for (first in seq.int(1, meta$nrOfRows, by = chunk_size)) {
      last <- min(first + chunk_size - 1, meta$nrOfRows)
      d <- read_fst(cfg$gedi_path, from = first, to = last, as.data.table = TRUE)
      counts["input"] <- counts["input"] + nrow(d)

      d[, screen_date := as.Date(origin + num(get(field["time"])), tz = "UTC")]
      d <- d[!is.na(screen_date) & screen_date >= start_date & screen_date <= end_date]
      counts["date"] <- counts["date"] + nrow(d)
      d[, screen_lon := num(get(field["lon"]))]
      d[, screen_lat := num(get(field["lat"]))]
      d <- d[is.finite(screen_lon) & is.finite(screen_lat) &
               abs(screen_lon) <= 180 & abs(screen_lat) <= 90]
      counts["coordinates"] <- counts["coordinates"] + nrow(d)
      if (!nrow(d)) next

      pts <- st_as_sf(as.data.frame(d[, .(screen_lon, screen_lat)]),
                      coords = c("screen_lon", "screen_lat"), crs = 4326)
      d <- d[lengths(st_intersects(pts, forest)) > 0L]
      counts["forest"] <- counts["forest"] + nrow(d)

      d <- d[num(get(field["quality"])) == 1 & num(get(field["degrade"])) == 0]
      counts["quality"] <- counts["quality"] + nrow(d)
      d <- d[is.finite(num(get(field["cover"]))) & num(get(field["cover"])) >= 0.05]
      counts["cover"] <- counts["cover"] + nrow(d)
      d <- d[is.finite(num(get(field["rh98"]))) & num(get(field["rh98"])) >= 2]
      counts["rh98"] <- counts["rh98"] + nrow(d)
      d <- d[is.finite(num(get(field["fhd"])))]
      counts["fhd"] <- counts["fhd"] + nrow(d)
      if (!nrow(d)) next

      d[, slope_degree := extract_values(slope, d)]
      d <- d[is.finite(slope_degree) & slope_degree < 10]
      counts["slope"] <- counts["slope"] + nrow(d)
      if (!nrow(d)) next

      d[, ndvi_mean := extract_values(ndvi, d)]
      d <- d[is.finite(ndvi_mean) & ndvi_mean >= 0.20]
      counts["ndvi"] <- counts["ndvi"] + nrow(d)
      if (!nrow(d)) next

      ids <- d[[field["shot"]]]
      if (is.double(ids) && !inherits(ids, "integer64")) {
        stop("Shot numbers are stored as ordinary doubles; verify original ID precision.")
      }
      if (inherits(ids, "integer64") && !requireNamespace("bit64", quietly = TRUE)) {
        stop("Install bit64 to preserve 64-bit shot identifiers.")
      }
      d[, shot_number := as.character(ids)]
      if (anyNA(d$shot_number) || any(!nzchar(d$shot_number))) {
        stop("Missing shot identifiers.")
      }
      d[, `:=`(lon = screen_lon, lat = screen_lat, source_year = yr,
               filter_ndvi_source_year = yr,
               gedi_date_fixed = as.character(screen_date))]
      d[, c("screen_date", "screen_lon", "screen_lat") := NULL]
      parts[[length(parts) + 1L]] <- d
    }
  }
  log <- data.table(year = yr, step = steps, retained = as.numeric(counts))
  result <- if (length(parts)) rbindlist(parts, use.names = TRUE, fill = TRUE) else NULL
  list(data = result, log = log)
}

results <- lapply(seq_len(nrow(config)), function(i) filter_year(config[i]))
logs <- rbindlist(lapply(results, `[[`, "log"))
annual <- logs[step == "ndvi", .(year, footprints = retained)]
annual[, percent_of_total := if (sum(footprints) > 0) {
  100 * footprints / sum(footprints)
} else NA_real_]
retained <- Filter(Negate(is.null), lapply(results, `[[`, "data"))
if (!length(retained)) stop("No footprints passed screening.")
combined <- rbindlist(retained, use.names = TRUE, fill = TRUE)
if (anyDuplicated(combined$shot_number)) {
  stop("Duplicate shot identifiers found; inspect the joined input records.")
}
write_fst(combined, file.path(output_dir, "GEDI_annual_NDVI_screened.fst"), compress = 50)
fwrite(logs, file.path(output_dir, "GEDI_screening_log.csv"))
fwrite(annual, file.path(output_dir, "GEDI_annual_NDVI_summary.csv"))
print(annual)
cat("Total retained footprints:", nrow(combined), "\n")
