# Mapping habitat suitability in eastern Madagascar

**Kavya Prabhakar · MSc Biodiversity and Conservation · Queen Mary University of London and Royal Botanic Gardens, Kew**

Where might *Sarcolaena eriophora* find suitable environmental conditions, and which of those places fall outside Madagascar’s protected areas?

![Continuous suitability and thresholded map for Sarcolaena eriophora in eastern Madagascar](figures/suitability.png)

*Original MSc analysis. Left, continuous suitability. Right, orange cells meet the 10th-percentile training-presence threshold. The legend’s “absent” means below threshold. Grey cells do not establish absence. White areas outside the modelling domain were not assessed.*

## What the maps suggest

The model highlights several patches along the east coast. Distance from the coast ranked highest among the predictors shown below. Predicted suitability fell most sharply close to the coast as distance inland increased. These associations can help prioritise surveys. They cannot establish which sites still have intact forest or support the species today.

**Conservation application.** I would first check unprotected patches against recent forest cover, land use and survey effort. A suitable patch with intact forest and few collections would be a stronger survey candidate than a high-scoring cell where the forest has been cleared.

## From specimens to a map

| Decision | Original analysis |
|---|---|
| Occurrences | Screened georeferenced GBIF records with CoordinateCleaner and retained one record per grid cell, leaving 42 presence cells. |
| Study domain | Merged 70 km buffers around cleaned occurrences. Generated one pseudo-absence per presence with a 10 km minimum separation from presences. |
| Predictors | Considered 19 WorldClim bioclimatic variables, elevation and distance to coast. Screened for separation between classes and filtered correlations at 0.9. |
| Evaluation | Used six spatial clusters for cross-validation. Compared GLM, MaxEnt, random forest and boosted regression trees. |
| Ensemble | Selected configurations by continuous Boyce index and took the median of predictions meeting the 0.25 performance threshold. |
| Coverage | Compared the thresholded prediction with terrestrial protected-area polygons. |

### Which variables mattered?

![Permutation importance showing distance to coast ranked first](figures/importance.png)

![Partial dependence curves for distance to coast, temperature and two precipitation predictors](figures/responses.png)

These plots show model behaviour. Distance from the coast can also reflect where botanists collected specimens. With only 42 presence cells, sensitivity to pseudo-absence placement and the study boundary deserves further testing. Predictor screening used the full sample before cross-validation, so a stronger performance assessment would repeat screening inside training folds and reserve independent spatial data for testing.

## Checking the protection estimate

The original category totals in km² were II 737, IV 127, V 217, VI 2,139, not applicable 479 and unreported 160. They sum to 3,859 km². Dividing by the reported 10,665 km² of modelled suitable area gives **36.2% before checking for overlapping designations**. The discussion’s alternative estimate of roughly 25% is unsupported by this table. Neither number is presented as verified unique coverage.

The original 15.32% refers to modelled cells in the buffered domain, not national land area. [The revised coverage calculation](R/coverage.R) dissolves overlapping polygons and weights partial cells. It needs the original spatial inputs to check the estimate. A protected-area boundary alone cannot establish management effectiveness.

## Running the portfolio edition

The three figures come from the original report. The scripts are an edited reconstruction of the course workflow and have not been rerun against the original inputs. This repository does not bundle those datasets or a frozen software environment.

1. Start R in the repository root. Install the packages below and any system libraries required by sf and terra.
2. Place aligned WGS84 GeoTIFFs covering Madagascar and the buffer in `data/environmental_data/`. Use a single resolution and filenames ending in `_bio_1.tif` through `_bio_19.tif` and `_elev.tif`. A regional crop is preferable for memory use.
3. Place the Madagascar terrestrial WDPA polygon shapefiles and sidecars in `data/WDPA_Madagascar/`. The script expects the MARINE field with value 0 for terrestrial sites. Record the release date and follow the provider’s terms.
4. Run the scripts below. The first queries GBIF online, so record counts may change. Inspect fold balance before interpreting metrics. For a future release, archive a cited GBIF download and record the grid resolution and data versions.

```r
install.packages(c("rgbif", "CoordinateCleaner", "rnaturalearth", "rnaturalearthdata",
  "tidyverse", "tidymodels", "tidysdm", "tidyterra", "terra", "patchwork",
  "sf", "DALEX", "exactextractr", "maxnet", "ranger", "xgboost"))
source("R/model.R")
source("R/coverage.R")
```

[Model code](R/model.R) saves the occurrence query, metrics, predictions, interpretation tables and session details under `output/`. The revised script matches layers by filename and calculates the threshold directly in place of the unavailable course helper. To audit the original map independently, provide the original binary raster as `output/suitable.tif` and run only the coverage script.

## Sources and credit

[GBIF](https://www.gbif.org/) · [WorldClim 2.1](https://www.worldclim.org/data/worldclim21.html) · [Natural Earth](https://www.naturalearthdata.com/) · [Protected Planet](https://www.protectedplanet.net/) · [tidysdm](https://evolecolgroup.github.io/tidysdm/)

Species analysis and figures by Kavya Prabhakar. Adapted from the 2025 RBG Kew MSc Spatial Analysis teaching workflow by Joseph White, Carolina Tovar, Moabe Fernandes, Felix Lim, Liam Trethowan and Jenny Williams. Portfolio editing and the proposed coverage audit were assisted by AI.
