# Independent coverage audit. Requires a 0/1 grid with NA outside the study domain.
library(terra)
library(sf)
x <- rast("output/suitable.tif")
stopifnot(nlyr(x) == 1, nzchar(crs(x)))
files <- list.files("data/WDPA_Madagascar", pattern = "[.]shp$",
                    recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
if (!length(files)) stop("Supply terrestrial WDPA polygon shapefiles.")
parts <- lapply(files, function(f) {
  pa <- st_read(f, quiet = TRUE)
  stopifnot("MARINE" %in% names(pa), !is.na(st_crs(pa)))
  keep <- as.character(pa$MARINE) %in% "0" &
    st_geometry_type(pa) %in% c("POLYGON", "MULTIPOLYGON")
  st_geometry(st_transform(pa[keep, ], 6933))
})
g <- do.call(c, parts)
if (!length(g)) stop("No terrestrial polygons. Check source fields.")
# Count each location once even where different designations overlap.
footprint <- st_union(st_make_valid(g))
footprint <- st_transform(st_sf(id = 1L, geometry = footprint), crs(x))
km <- cellSize(x, unit = "km", mask = TRUE)
total <- function(r) as.numeric(global(r, "sum", na.rm = TRUE)[1,1])
domain <- total(km)
suitable <- total(km * x)
stopifnot(is.finite(suitable), suitable > 0, suitable <= domain)
# Use fractional cell overlap on the original grid to avoid resampling classes.
hits <- terra::extract(km * x, vect(footprint), exact = TRUE)
stopifnot("fraction" %in% names(hits))
covered <- sum(hits[[2]] * hits$fraction, na.rm = TRUE)
stopifnot(covered >= 0, covered <= suitable + 1e-6)
summary_table <- data.frame(domain_km2 = domain, suitable_km2 = suitable,
  protected_suitable_km2 = covered, outside_km2 = suitable - covered,
  pct_suitable_within_domain = 100 * suitable / domain,
  pct_suitable_protected = 100 * covered / suitable)
print(summary_table)
write.csv(summary_table, "output/coverage.csv", row.names = FALSE)
