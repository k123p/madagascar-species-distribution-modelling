# Sarcolaena eriophora | Kavya Prabhakar
# Adapted from RBG Kew MSc Spatial Analysis course materials (2025).
# Joseph White, Carolina Tovar, Moabe Fernandes, Felix Lim, Liam Trethowan, Jenny Williams

# Portfolio edition. See README for required data and changes from the assessment.
for (folder in c("output/tables", "output/figures")) {
  dir.create(folder, showWarnings = FALSE, recursive = TRUE)
}


# Packages ----
library(rgbif)
library(CoordinateCleaner)
library(rnaturalearth)
library(rnaturalearthdata)
library(tidyverse)
library(tidysdm)
library(tidyterra)
library(terra)
library(patchwork)
library(sf)
library(DALEX)
library(exactextractr)

# Study boundary ----
mad <- vect(ne_countries(country = 'Madagascar', scale = 'medium'))
species_name <- c("Sarcolaena eriophora")

# Occurrence query ----
gbif_download <- occ_search(scientificName = species_name, hasCoordinate = TRUE, country = 'MG', limit = 10000)
gbif_data <- gbif_download$data
saveRDS(gbif_data, "output/gbif.rds")
head(gbif_data)

# Environmental predictors ----
paths <- list.files("data/environmental_data", pattern = "[.]tif$", full.names = TRUE,
                    recursive = TRUE, ignore.case = TRUE)
ids <- c(paste0("bio_", 1:19), "elev")
keys <- sub("^.*_(bio_[0-9]+|elev)[.]tif$", "\\1", basename(paths))
if (anyDuplicated(keys) || !all(ids %in% keys)) stop("Check WorldClim filenames and duplicates.")
env_vars <- terra::rast(paths[match(ids, keys)])
stopifnot(terra::is.lonlat(env_vars), terra::nlyr(env_vars) == 20)
names(env_vars) <- c("mean_ann_t","mean_diurnal_t_range","isothermality","t_seas",
  "max_t_warm_m","min_t_cold_m","t_ann_range","mean_t_wet_q","mean_t_dry_q",
  "mean_t_warm_q","mean_t_cold_q","ann_p","p_wet_m","p_dry_m","p_seas",
  "p_wet_q","p_dry_q","p_warm_q","p_cold_q","elev")
mad <- terra::project(mad, terra::crs(env_vars))
plot(env_vars[[1]], main = names(env_vars)[[1]])
template_rast <- env_vars[[1]]
coast_lines <- as.lines(mad)
coast_rast <- rasterize(coast_lines, template_rast, field = 1)
dist_coast <- distance(coast_rast)
land_rast  <- rasterize(mad, template_rast, field = 1)
dist_coast <- mask(dist_coast, land_rast)
dist_coast <- dist_coast / 1000
env_vars <- c(env_vars, dist_coast)
names(env_vars)[length(names(env_vars))] <- "dist_coast"
plot(env_vars[["dist_coast"]], main = "Distance to coast (km)")
lines(mad, add = TRUE)

# Coordinate quality checks ----
spp_raw <- gbif_data %>%
  dplyr::select(gbifID, scientificName, latitude = decimalLatitude, longitude = decimalLongitude)
spp_raw <- spp_raw %>%
  clean_coordinates(
    species = 'scientificName',
    lon = "longitude",
    lat = "latitude",
    value = "spatialvalid",
    tests = c("capitals", "centroids", "equal", "gbif", "institutions", "seas",
              "zeros"))
head(spp_raw)
spp_clean <- spp_raw %>%
  filter(.summary == TRUE) %>%
  dplyr::select(gbifID, scientificName, latitude, longitude)
ggplot() +
  geom_spatvector(data = mad) +
  geom_point(data = spp_raw, aes(x = longitude, y = latitude)) +
  labs(title = 'Raw GBIF data') +
  theme_bw() +
  ggplot() +
  geom_spatvector(data = mad) +
  geom_point(data = spp_clean, aes(x = longitude, y = latitude), col = 'forestgreen') +
  labs(title = 'Cleaned GBIF data') +
  theme_bw()

# 70 km study buffer ----
spp_clean_vect <- vect(
  as.data.frame(spp_clean),
  geom = c("longitude", "latitude"),
  crs  = crs(env_vars)
)
aoi_buffer <- buffer(spp_clean_vect, width = 70000)
aoi <- terra::aggregate(aoi_buffer)
if (crs(aoi) != crs(env_vars)) {
  aoi <- project(aoi, crs(env_vars))
}
plot(mad)
plot(aoi, add = TRUE)
plot(spp_clean_vect, add = TRUE)
env_vars <- crop(env_vars, aoi, mask = TRUE)
plot(env_vars[[1]], main = names(env_vars[[1]]))
lines(aoi)

# One record per raster cell ----
set.seed(1234567)
spp_thin <- thin_by_cell(spp_clean, raster = env_vars[[1]])
nrow(spp_thin)
spp_thin <- st_as_sf(
  spp_thin,
  coords = c("longitude", "latitude"),
  crs    = crs(env_vars)
)
ggplot() +
  geom_spatraster(data = env_vars[[1]]) +
  scale_fill_cross_blended_c(palette = "arid", direction = -1) +
  geom_sf(data = spp_thin) +
  theme_void() +
  guides(fill = "none")

# Matched pseudo-absences ----
set.seed(100)
spp_all <- sample_pseudoabs(data = spp_thin,
                            raster = env_vars,
                            n = 1 * nrow(spp_thin),
                            method = c('dist_min', 10000),
                            class_label = "pseudoabs",
                            return_pres = TRUE)
ggplot() +
  geom_spatraster(data = env_vars[[1]]) +
  scale_fill_cross_blended_c(palette = 'arid', direction = -1) +
  geom_sf(data = spp_all[spp_all$class == 'presence',], col = '#F8766D') +
  theme_bw() +
  guides(fill="none") +
  ggplot() +
  geom_spatraster(data = env_vars[[1]]) +
  scale_fill_cross_blended_c(palette = 'arid', direction = -1) +
  geom_sf(data = spp_all, aes(col = class)) +
  theme_bw() +
  guides(fill="none")

# Predictor screening ----
spp_all <- spp_all %>%
  bind_cols(terra::extract(env_vars, spp_all, ID = FALSE))
spp_all %>%
  plot_pres_vs_bg(class)
dist_env_vars <- spp_all %>%
  dist_pres_vs_bg(class)
top15_vars <- names(dist_env_vars[1:15])
vars_uncor <- filter_collinear(env_vars[[top15_vars]], cutoff = 0.9, method = "cor_caret")
vars_uncor
spp_all <- spp_all %>% dplyr::select(all_of(c(vars_uncor, "class")))
env_vars <- env_vars[[vars_uncor]]
spp_all %>%
  plot_pres_vs_bg(class)

# Six spatial clusters ----
n_blocks <- 6
set.seed(100)
spp_cv <- spatial_clustering_cv(data = spp_all,
                                cluster_function = 'kmeans',
                                v = n_blocks)
tidysdm::check_splits_balance(spp_cv, 'class')
autoplot(spp_cv, aes(shape = class)) +
  geom_spatvector(data = mad, fill = NA) +
  theme_void()

# Candidate workflows ----
spp_rec <- recipe(spp_all, formula = class ~ .)
spp_models <- workflow_set(
  preproc = list(default = spp_rec),
  models = list(
    maxent = sdm_spec_maxent(tune = 'sdm'),
    rf     = sdm_spec_rf(tune = 'sdm'),
    gbm    = sdm_spec_boost_tree(tune = 'sdm'),
    glm    = sdm_spec_glm()
  ),
  cross = TRUE
) %>%
  option_add(control = control_ensemble_grid())
set.seed(1)
spp_models <- spp_models %>%
  workflow_map(
    'tune_grid',
    resamples = spp_cv,
    grid      = 10,
    metrics   = sdm_metric_set(),
    verbose   = TRUE
  )
spp_models %>% collect_metrics()
autoplot(spp_models)

# Select by continuous Boyce index ----
spp_ensemble <- simple_ensemble() %>%
  add_member(spp_models, metric = "boyce_cont")
autoplot(spp_ensemble)
(eval_metrics <- spp_ensemble %>% collect_metrics())
write_csv(eval_metrics, 'output/tables/evaluation_metrics.csv')

# Median prediction ----
pred_prob <- predict_raster(
  spp_ensemble,
  env_vars,
  metric_thresh = c("boyce_cont", 0.25),
  fun = "median")
ggplot() +
  geom_spatraster(data = pred_prob,
                  aes(fill = median)) +
  scale_fill_whitebox_c(palette = 'high_relief', direction = -1,
                        name = 'Habitat\nsuitability',
                        limits = c(0,1)) +
  geom_sf(data = spp_all[spp_all$class == 'presence',],
          size = 0.5, alpha = 0.25) +
  geom_spatvector(data = mad, fill = 'transparent') +
  theme_bw()

# Training-presence threshold ----
scores <- terra::extract(pred_prob, terra::vect(spp_thin), ID = FALSE)[[1]]
stopifnot(all(is.finite(scores)))
cutoff <- unname(quantile(scores, 0.10))
pred_binary <- terra::ifel(pred_prob >= cutoff, 1, 0)
writeRaster(pred_binary, "output/suitable.tif", overwrite = TRUE)
writeRaster(pred_prob, "output/scores.tif", overwrite = TRUE)
ggplot() +
  geom_spatraster(data = pred_prob,
                  aes(fill = median)) +
  scale_fill_whitebox_c(palette = 'high_relief', direction = -1,
                        name = 'Habitat\nsuitability',
                        limits = c(0,1)) +
  geom_sf(data = spp_all[spp_all$class == 'presence',],
          size = 0.5, alpha = 0.25) +
  geom_spatvector(data = mad, fill = 'transparent') +
  theme_bw() +
  ggplot() +
  geom_spatraster(data = as.factor(pred_binary)) +
  scale_fill_manual(values = c('gray90', 'orange'),
                    na.value = 'transparent',
                    name = 'Binary distribution',
                    labels = c('below threshold', 'suitable')) +
  geom_sf(data = spp_all[spp_all$class == 'presence',],
          size = 0.5, alpha = 0.25, col = 'black') +
  geom_spatvector(data = mad, fill = 'transparent') +
  theme_bw() +
  plot_annotation(tag_levels = 'A', tag_suffix = ')')
ggsave('output/figures/1_map_predictions.png',
       width = 8.23, height = 4.9, dpi = 320)
capture.output(sessionInfo(), file = "output/session.txt")

# Model interpretation. Compare rankings across candidate algorithms.
explain_models <- explain_tidysdm(spp_ensemble)
vi <- DALEX::model_parts(explain_models, type = "variable_importance")
ranking <- as.data.frame(vi) %>%
  filter(variable %in% names(env_vars)) %>%
  group_by(variable) %>%
  summarise(mean_loss = mean(dropout_loss, na.rm = TRUE)) %>%
  arrange(desc(mean_loss))
write_csv(ranking, "output/tables/importance.csv")
profiles <- DALEX::model_profile(explain_models, variables = head(ranking$variable, 4))
write_csv(as.data.frame(profiles$agr_profiles), "output/tables/profiles.csv")
