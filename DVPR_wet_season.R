#Classification of habitat and vegetation - wet season--------------
setwd("~/Drive/Earth Sciences/Thesis_Botswana/R-scripts")

library(RStoolbox)
library(spatialEco)
library(terra)
library(leaflet)
library(rpart)
library(tidyverse)
library(sf)
library(scales)
library(ggspatial)
library(randomForest)
library(VegSpecIndex)
library(caret)
library(rstac)
library(writexl)
library(dunn.test)
library(httr2)
library(tidyterra)
library(optRF)
library(patchwork)
library(corrplot)

dvpr_boundary = vect("doc.kml")
dvpr_projected = project(dvpr_boundary, crs('EPSG:32734'))

habitat_levels = c(
  "Deception valley grassland",
  "Mixed Acacia woodland",
  "Sandveld shrubland",
  "Cartophractus alexandri communities",
  "Tall Terminalia pruinioides forest"
)

classified_colors = c('Sandveld shrubland' = '#486421', 
                      'Mixed Acacia woodland'= "#ab946b", 
                      'Deception valley grassland' = "#16B85A", 
                      'Bare soil' = '#EDE9E4', 
                      'Tall Terminalia pruinioides forest' = '#520c61',
                      'Cartophractus alexandri communities' = '#D1C4E9',
                      'Water' = '#651FFF')

#Load Sentinel 2
granule_dir = 'D:/Layers_classification/S2C_MSIL2A_20260504T081611_N0512_R121_T34KGB_20260504T140204.SAFE/S2C_MSIL2A_20260504T081611_N0512_R121_T34KGB_20260504T140204.SAFE/GRANULE/L2A_T34KGB_A008671_20260504T084023/IMG_DATA'
granule_dir = gsub("\n", "", granule_dir)

b10_files = list.files(
  file.path(granule_dir, "R10m"),
  pattern = "B0(2|3|4|8)_10m\\.jp2$",
  full.names = TRUE
)

b20_files = list.files(
  file.path(granule_dir, "R20m"),
  pattern = "B(05|06|07|8A|11|12)_20m\\.jp2$",
  full.names = TRUE
)

b60_files = list.files(
  file.path(granule_dir, 'R60m'),
  pattern = 'B(01|09)_60m\\.jp2$',
  full.names = TRUE
)

b10_files = b10_files[order(basename(b10_files))]
b20_files = b20_files[order(basename(b20_files))]
b60_files = b60_files[order(basename(b60_files))]

s2_10m_sept = rast(b10_files)
names(s2_10m_sept) = c("B02", "B03", "B04", "B08")

s2_20m_sept = rast(b20_files)
names(s2_20m_sept) = c("B05", "B06", "B07", "B08A", "B11", "B12")

s2_60m_sept = rast(b60_files)
names(s2_60m_sept) = c('B01', 'B09')

s2_20m_to_10m = resample(
  s2_20m_sept,
  s2_10m_sept,
  method = "bilinear"
)

s2_60m_to_10m = resample(
  s2_60m_sept,
  s2_10m_sept,
  method = 'bilinear'
)
s2_all_10m_sept = c(s2_10m_sept, s2_20m_to_10m, s2_60m_to_10m)

crop_sent_sept = crop(s2_all_10m_sept, dvpr_projected, mask = TRUE)

writeRaster(crop_sent_sept, 'D:/Layers_Classification/Sentinel_2_April_resampled.tif')
crop_sent_sept = rast('D:/Layers_Classification/Sentinel_2_April_resampled.tif')


#Sentinel 1 data download--------------------------------------------
bb = ext(dvpr_boundary)
bbox_vec = c(bb$xmin, bb$ymin, bb$xmax, bb$ymax)

s = stac("https://stac.dataspace.copernicus.eu/v1")

items = s |>
  stac_search(
    collections = "sentinel-1-global-mosaics",
    datetime    = "2026-04-01T00:00:00Z/2026-04-30T23:59:59Z",
    bbox        = bbox_vec
  ) |>
  get_request()

token_resp = request("https://identity.dataspace.copernicus.eu/auth/realms/CDSE/protocol/openid-connect/token") |>
  req_body_form(
    grant_type = "password",
    username   = "stijn.geukes@gmail.com",
    password   = "Jw7/72Grz9#3E$p",
    client_id  = "cdse-public"
  ) |>
  req_perform() |>
  resp_body_json()

token = token_resp$access_token
assets = items$features[[1]]$assets
vv_url = assets$VV$alternate$https$href
vh_url = assets$VH$alternate$https$href

request(vv_url) |>
  req_auth_bearer_token(token) |>
  req_perform(path = "S1_VV_april2026.tif")

request(vh_url) |>
  req_auth_bearer_token(token) |>
  req_perform(path = "S1_VH_april2026.tif")


vh_april = rast('S1_VH_april2026.tif')
vh_april = crop(vh_april, dvpr_projected, mask = TRUE)
vv_april = rast('S1_VV_april2026.tif')
vv_april = crop(vv_april, dvpr_projected, mask = TRUE)



#Resampled to 10 metres---------------------------------------------------------------
sentinel2 = rast('D:/Layers_Classification/Sentinel_2_April_resampled.tif')

planet = rast("D:/Layers_classification/2026-04-03_DVPR_psscene_analytic_sr_udm2/composite.tif")
names(planet) = c('Blue planet', 'Green planet','Red planet', 'NIR planet')
planet = resample(planet, sentinel2, method = 'bilinear')

dir = "D:/Layers_classification/GEDI_L4D_Imputed_Waveforms_2455_2-20260324_112004"
files = list.files(dir, pattern = "\\.tif$", full.names = TRUE)
gedi_stack = rast(files)
names(gedi_stack) = c('agbd', 'cover_z_000', 'rh_010', 'rh_020','rh_030','rh_040','rh_050','rh_060','rh_070','rh_080','rh_090','rh_095','rh_098')
gedi_dvpr = crop(gedi_stack, dvpr_projected, mask = TRUE)
gedi_dvpr = resample(gedi_dvpr, sentinel2, method = 'Bilinear')

vv_april = resample(vv_april, sentinel2, method = 'Bilinear')
vh_april = resample(vh_april, sentinel2, method = 'Bilinear')

#VIS
Blue = sentinel2$B02
Green = sentinel2$B03
Red = sentinel2$B04
NIR = sentinel2$B08
SWIR = sentinel2$B11
ARVI = ARVI(Blue, Red, Green)
AVI = AVI(NIR, Red)
BSI = BSI(SWIR, Red, NIR, Blue)
DVI = DVI(NIR, Red)
EVI = EVI(NIR, Red, Blue)
GCI = GCI(NIR, Green)
GLI = GLI(Green, Red, Blue)
GNDVI = GNDVI(NIR, Green)
MSAVI = MSAVI(NIR, Red)
NDMI = NDMI(NIR, SWIR)
NDVI = NDVI(NIR, Red)
NDWI = NDWI(Green, NIR)
RVI = RVI(NIR, Red)
SAVI = SAVI(NIR, Red, 0.5)
SI = SI(Blue, Green, Red)
VARI = VARI(Green, Red, Blue)
beepr::beep(3)

vegetation_indices = c(ARVI, BSI, DVI, EVI, GCI, GLI, GNDVI, MSAVI,
                       NDMI, NDVI, NDWI, RVI, SAVI, VARI)

names(vegetation_indices) = c('ARVI', 'BSI', 'DVI', 'EVI', 'GCI', 'GLI', 
                              'GNDVI', 'MSAVI', 'NDMI', 'NDVI', 'NDWI', 'RVI',
                              'SAVI', 'VARI')

srtm_topography = rast('dvpr_height_srtm.tif')
dvpr_topography = crop(srtm_topography, dvpr_boundary, mask = TRUE)
slope_dvpr = terrain(dvpr_topography, v = 'slope')
ruggedness_dvpr = terrain(dvpr_topography, v = 'TRIriley')
geomorph_layers = c(dvpr_topography,slope_dvpr, ruggedness_dvpr)
geomorph_layers = project(geomorph_layers, crs(sentinel2))
geomorph_layers = resample(geomorph_layers, sentinel2, method = 'bilinear')
names(geomorph_layers) = c('Elevation', 'Slope', 'Terrain Ruggedness Index')
geomorph_layers
fulltile = c(planet, sentinel2, vv_april, vh_april, gedi_dvpr, vegetation_indices, geomorph_layers)


#Alpha earth seperated by polygons

#Google AlphaEarth---------------------------------------------------------------------------------------
tile = rast('embedding_2025_tile.tif')
tilecrop = crop(tile, dvpr_projected, mask = TRUE)

trainingsamples = vect('full_training_samples_2026-04.shp')
trainingsamples$ID = 1:nrow(trainingsamples)
trainingsamples_projected = project(trainingsamples, crs(tilecrop))

set.seed(250701)
poly_split = createDataPartition(trainingsamples_projected$Classname, p = 0.7, list = FALSE)

train_polys = trainingsamples_projected[poly_split, ]
valid_polys = trainingsamples_projected[-poly_split, ]

train_data = terra::extract(tilecrop, train_polys, na.rm = TRUE)
train_data$Classname  = train_polys$Classname[train_data$ID]
train_data$Classvalue = train_polys$Classvalue[train_data$ID]
train_data = na.omit(train_data)

valid_data = terra::extract(tilecrop, valid_polys, na.rm = TRUE)
valid_data$Classname  = valid_polys$Classname[valid_data$ID]
valid_data$Classvalue = valid_polys$Classvalue[valid_data$ID]
valid_data = na.omit(valid_data)

exclude_cols = c("ID", "Classname", "Classvalue")
pred_cols = names(train_data)[!names(train_data) %in% exclude_cols]
#TUNE=========================================================================
best_mtry = tuneRF(
  x = train_data[, pred_cols],
  y = as.factor(train_data$Classname),
  stepFactor = 2,
  improve = 0.01,
  ntreeTry = 100,
  trace = TRUE,
  plot = TRUE
)

best_mtry_value = best_mtry[which.min(best_mtry[, "OOBError"]), "mtry"]



rf_model = randomForest(
  x = train_data[, pred_cols],
  y = as.factor(train_data$Classname),
  importance = TRUE,
  mtry = best_mtry_value,
  ntree = 2000
)

plot(rf_model)

#RUNMODEL===============================================================
rf_model = randomForest(
  x = train_data[, pred_cols],
  y = as.factor(train_data$Classname),
  importance = TRUE,
  mtry = 16,
  ntree = 300
)

predictions = predict(rf_model, newdata = valid_data[, pred_cols])

conf_matrix = confusionMatrix(
  data      = predictions,
  reference = as.factor(valid_data$Classname)
)

conf_overall = as.data.frame(conf_matrix$overall)
conf_byclass = as.data.frame(conf_matrix$byClass)
conf_table   = as.data.frame(conf_matrix$table)

write.csv(conf_overall, "csv/confusion_overall_AlphaEarth_tuned.csv")
write.csv(conf_byclass, "csv/confusion_byclass_AlphaEarth_tuned.csv")
write.csv(conf_table, "csv/confusion_matrix_AlphaEarth_tuned.csv")

#variable importance------------------------------------
importance_df = as.data.frame(importance(rf_model))
importance_df$Layer = rownames(importance_df)

write.csv(importance_df, "importance_2026-04_alphaearth_tuned.csv", row.names = FALSE)

#classify raster-------------------------------------
classified_raster = predict(tilecrop, rf_model, type = "response", na.rm = TRUE)

writeRaster(classified_raster, 'classified_raster_alphaearth_tuned.tif')

#plotting
plot(classified_raster)
unique(classified_raster$class)
classified_colors = c('Sandveld shrubland' = '#486421', 
                      'Mixed Acacia woodland'= "#ab946b", 
                      'Deception valley grassland' = "#16B85A", 
                      'Bare soil' = '#EDE9E4', 
                      'Tall Terminalia pruinioides forest' = '#520c61',
                      'Cartophractus alexandri communities' = '#D1C4E9',
                      'Water' = '#651FFF')

latlon_classified = project(classified_raster, crs(dvpr_boundary))

classified_df = as.data.frame(latlon_classified, xy = TRUE)

c_plot = ggplot(classified_df, aes(x = x, y = y, fill = class)) +
  geom_raster() +
  scale_fill_manual(values = classified_colors)+
  coord_equal() +
  theme_light() +
  labs(fill = "Class", x = "Longitude (°)", y = "Latitude (°)") +
  theme(legend.position = "right")+
  annotation_north_arrow(location = 'tl', style = north_arrow_nautical, height = unit(1, 'cm'), width = unit(1, 'cm'))

ggsave(c_plot, filename = 'plots/classified_alphaearth_tuned.png', width = 10, height = 5, dpi = 300)
beepr::beep(3)


#by polygon 10m-----------------------------------------------------------------------------------------------------------
#train model
trainingsamples = vect('full_training_samples_2026-04.shp')
trainingsamples$ID = 1:nrow(trainingsamples)
trainingsamples_projected = project(trainingsamples, crs(fulltile))

set.seed(250701)
poly_split = createDataPartition(trainingsamples_projected$Classname, p = 0.7, list = FALSE)

train_polys = trainingsamples_projected[poly_split, ]
valid_polys = trainingsamples_projected[-poly_split, ]

# Extract pixel values per polygon split
train_data = terra::extract(fulltile, train_polys, na.rm = TRUE)
train_data$Classname  = train_polys$Classname[train_data$ID]
train_data$Classvalue = train_polys$Classvalue[train_data$ID]
train_data = na.omit(train_data)

valid_data = terra::extract(fulltile, valid_polys, na.rm = TRUE)
valid_data$Classname  = valid_polys$Classname[valid_data$ID]
valid_data$Classvalue = valid_polys$Classvalue[valid_data$ID]
valid_data = na.omit(valid_data)

exclude_cols = c("ID", "Classname", "Classvalue")
pred_cols = names(train_data)[!names(train_data) %in% exclude_cols]

best_mtry = tuneRF(
  x = train_data[, pred_cols],
  y = as.factor(train_data$Classname),
  stepFactor = 1.5,
  improve = 0.01,
  ntreeTry = 100,
  trace = TRUE,
  plot = TRUE
)

best_mtry_value = best_mtry[which.min(best_mtry[, "OOBError"]), "mtry"]

rf_model_10m = randomForest(
  x = train_data[, pred_cols],
  y = as.factor(train_data$Classname),
  importance = TRUE,
  mtry = 28,
  ntree = 2000
)

plot(rf_model)
#Plot tuning results-------------------------------------------------
mtry_df = as.data.frame(best_mtry)
colnames(mtry_df) = c("mtry", "OOBError")

p1 = ggplot(mtry_df, aes(x = mtry, y = OOBError)) +
  geom_line(color = "steelblue", linewidth = 1) +
  geom_point(color = "steelblue", size = 3) +
  labs(x = "mtry", y = "OOB Error") +
  theme_minimal()

oob_df = as.data.frame(rf_model$err.rate)
oob_df$ntree = 1:nrow(oob_df)

oob_long = pivot_longer(oob_df, cols = -ntree,
                         names_to = "Class", values_to = "Error")

p2 = ggplot(oob_long, aes(x = ntree, y = Error, color = Class)) +
  geom_line(linewidth = 0.8) +
  geom_vline(xintercept = 550, linetype = "dashed", color = "red") +
  labs(x = "Number of Trees", y = "OOB Error") +
  theme_minimal() +
  theme(legend.position = "right")

tune_plot = p1 + p2
tune_plot
ggsave(tune_plot, filename = 'plots/tuneplots.png', height = 5, width = 10, dpi = 300)


#Run the tuned model-------------------------------------------------
rf_model = randomForest(
  x = train_data[, pred_cols],
  y = as.factor(train_data$Classname),
  importance = TRUE,
  mtry = best_mtry_value,
  ntree = 550
)

predictions = predict(rf_model, newdata = valid_data[, pred_cols])

conf_matrix = confusionMatrix(
  data      = predictions,
  reference = as.factor(valid_data$Classname)
)

conf_overall = as.data.frame(conf_matrix$overall)
conf_byclass = as.data.frame(conf_matrix$byClass)
conf_table   = as.data.frame(conf_matrix$table)

write.csv(conf_overall, "csv/confusion_overall_10m_tuned.csv")
write.csv(conf_byclass, "csv/confusion_byclass_10m_tuned.csv")
write.csv(conf_table,   "csv/confusion_matrix_10m_tuned.csv")

#variable importance------------------------------------
importance_df = as.data.frame(importance(rf_model))
importance_df$Layer = rownames(importance_df)

write.csv(importance_df, "importance_10m_tuned.csv", row.names = FALSE)


#classify raster-------------------------------------
classified_raster = predict(fulltile, rf_model, type = "response", na.rm = TRUE)

writeRaster(classified_raster, 'classified_raster_10m_tuned.tif', overwrite = TRUE)

#plotting

classified_colors = c('Sandveld shrubland' = '#486421', 
                      'Mixed Acacia woodland'= "#ab946b", 
                      'Deception valley grassland' = "#16B85A", 
                      'Bare soil' = '#EDE9E4', 
                      'Tall Terminalia pruinioides forest' = '#520c61',
                      'Cartophractus alexandri communities' = '#D1C4E9',
                      'Water' = '#651FFF')

test = ggplot()+
  geom_spatraster(data = classified_raster, maxcell = ncell(classified_raster))+
  scale_fill_manual(values = classified_colors,
                    na.value = 'transparent',
                    name = 'Habitat type',
                    na.translate = FALSE,
                    labels = c(
                      'Bare soil',
                      'Cartophractus communities',
                      'Deception Valley grassland',
                      'Mixed Acacia woodland',
                      'Sandveld Shrubland',
                      'Tall Terminalia forest',
                      'Water'
                    ))+
  theme_minimal()
  
ggsave(test, filename = 'plots/habitat_type_dvpr.png', height = 5, width = 10, dpi = 300)
beepr::beep(3)

#By polygon 3m----------------------------------------------------------------------------------------------
all_raster = rast('D:/Layers_classification/all_rasters_randomForest.tiff')

#TRAIN CLASSIFIER----------------------------------------------------------
trainingsamples = vect('full_training_samples_2026-04.shp')
trainingsamples$ID = 1:nrow(trainingsamples)
trainingsamples_projected = project(trainingsamples, crs(all_raster))

set.seed(250701)
poly_split = createDataPartition(trainingsamples_projected$Classname, p = 0.7, list = FALSE)

train_polys = trainingsamples_projected[poly_split, ]
valid_polys = trainingsamples_projected[-poly_split, ]

# Extract pixel values per polygon split
train_data = terra::extract(all_raster, train_polys, na.rm = TRUE)
train_data$Classname  = train_polys$Classname[train_data$ID]
train_data$Classvalue = train_polys$Classvalue[train_data$ID]
train_data = na.omit(train_data)

valid_data = terra::extract(all_raster, valid_polys, na.rm = TRUE)
valid_data$Classname  = valid_polys$Classname[valid_data$ID]
valid_data$Classvalue = valid_polys$Classvalue[valid_data$ID]
valid_data = na.omit(valid_data)

exclude_cols = c("ID", "Classname", "Classvalue")
pred_cols = names(train_data)[!names(train_data) %in% exclude_cols]

rf_model = randomForest(
  x = train_data[, pred_cols],
  y = as.factor(train_data$Classname),
  importance = TRUE,
  ntree = 500
)
beepr::beep(3)

predictions = predict(rf_model, newdata = valid_data[, pred_cols])

conf_matrix = confusionMatrix(
  data      = predictions,
  reference = as.factor(valid_data$Classname)
)


conf_overall = as.data.frame(conf_matrix$overall)
conf_byclass = as.data.frame(conf_matrix$byClass)
conf_table   = as.data.frame(conf_matrix$table)

write.csv(conf_overall, "csv/confusion_overall_3m_poly.csv")
write.csv(conf_byclass, "csv/confusion_byclass_3m_poly.csv")
write.csv(conf_table,   "csv/confusion_matrix_3m_poly.csv")

#variable importance------------------------------------
importance_df = as.data.frame(importance(rf_model))
importance_df$Layer = rownames(importance_df)

p_importance = importance_df %>%
  arrange(desc(MeanDecreaseGini)) %>%
  mutate(Layer = fct_reorder(Layer, MeanDecreaseGini)) %>%
  ggplot(aes(x = MeanDecreaseGini, y = Layer)) +
  geom_col(fill = "#3498db") +
  theme_minimal() +
  labs(
    title = "Variable Importance",
    x     = "Layer",
    y     = "Mean Decrease Gini"
  )

ggsave(p_importance, filename = 'plots/gini_importance_rf_3m_poly.png', height = 10, width = 5, dpi = 300)

write.csv(importance_df, "importance_2026-04_3m_poly.csv", row.names = FALSE)


#classify raster-------------------------------------
classified_raster = predict(all_raster, rf_model, type = "response", na.rm = TRUE)

writeRaster(classified_raster, 'classified_raster_2026-04_3m_poly.tif')

classified_raster = rast('classified_raster_2026-04_3m_poly.tif')
#plotting
plot(classified_raster)
unique(classified_raster$class)

latlon_classified = project(classified_raster, crs(dvpr_boundary))

classified_df = as.data.frame(latlon_classified, xy = TRUE)

c_plot = ggplot(classified_df, aes(x = x, y = y, fill = class)) +
  geom_raster() +
  scale_fill_manual(values = classified_colors)+
  coord_equal() +
  theme_light() +
  labs(fill = "Class", x = "Longitude (°)", y = "Latitude (°)") +
  theme(legend.position = "right")+
  annotation_north_arrow(location = 'tl', style = north_arrow_nautical, height = unit(1, 'cm'), width = unit(1, 'cm'))

ggsave(c_plot, filename = 'plots/classified_plot_2026-04_3m_poly.png', width = 10, height = 5, dpi = 200)

beepr::beep(3)

#richness--------------------------------------------
class_rast = rast('classified_raster_10m_tuned.tif')
class_masked = class_rast
class_masked[class_rast %in% c("Bare soil", "Water")] = NA
class_numeric = as.numeric(class_masked)
richness_100m = aggregate(class_numeric, fact = 10, fun = function(x, ...) {
  length(unique(na.omit(x)))
})


richness = ggplot() +
  geom_spatraster(data = richness_100m) +
  scale_fill_gradientn(colours = hcl.colors(5, "Inferno"),
    name = "# of habitat types",
    breaks = 1:5,
    limits = c(1, 5),
    na.value = "transparent") +
  annotation_scale(location = "bl", width_hint = 0.3) +
  annotation_north_arrow(location = "tl", which_north = "true",
                         style = north_arrow_fancy_orienteering()) +
  theme_minimal() +
  theme(legend.position = "right",
    axis.text = element_text(size = 10),
    panel.grid = element_line(colour = "grey90")
  )
ggsave(richness, filename = 'plots/habitatrichness100m.png', height = 5, width = 9, dpi = 600)



#Generic functional resource richness========================
Habitat_raster = rast('classified_raster_10m_tuned.tif')
unique(Habitat_raster$class)

grass = Habitat_raster$class == 'Deception valley grassland'
acacia = Habitat_raster$class == 'Mixed Acacia woodland'
sandveld = Habitat_raster$class == 'Sandveld shrubland'
trumpet = Habitat_raster$class == 'Cartophractus alexandri communities'
terminalia = Habitat_raster$class == 'Tall Terminalia pruinioides forest'

#White rhino
HQW = grass + acacia
StW = acacia
ReW = sandveld + terminalia
BrW = sandveld + terminalia
BuW = sandveld + terminalia

rasters = list(HQW, StW, ReW, BrW, BuW)
agg_binary = lapply(rasters, function(r) {
  r_agg = aggregate(r, fact = 10, fun = "sum", na.rm = TRUE)
  r_bin = ifel(r_agg > 0, 1L, 0L)
  return(r_bin)
})
stack = rast(agg_binary)
resultW = app(stack, fun = sum, na.rm = TRUE)
writeRaster(resultW, "whiterhino_resource_richness.tif", overwrite = TRUE)

FRRW = ggplot()+
  geom_spatraster(data = resultW)+
  scale_fill_gradientn(colours = hcl.colors(5, "Inferno"),
                       name = "Resource types",
                       breaks = 1:5,
                       limits = c(1, 5),
                       na.value = "transparent") +
  theme_minimal() +
  labs(title = 'Ceratotherium simum')+
  annotation_scale(location = "bl", width_hint = 0.3) +
  theme(plot.title = element_text(face = "italic", size = 10),
        legend.position = "right",
        legend.title = element_text(size = 10),
        axis.text = element_text(size = 7),
        panel.grid = element_line(colour = "grey90"))


#Black rhino
HQB = grass + acacia + sandveld + terminalia
StB = grass + acacia
ReB = acacia + sandveld + trumpet + terminalia
BrB = acacia + sandveld
BuB = sandveld

rasters = list(HQB, StB, ReB, BrB, BuB)
agg_binary = lapply(rasters, function(r) {
  r_agg = aggregate(r, fact = 10, fun = "sum", na.rm = TRUE)
  r_bin = ifel(r_agg > 0, 1L, 0L)
  return(r_bin)
})
stack = rast(agg_binary)
resultB = app(stack, fun = sum, na.rm = TRUE)
writeRaster(resultB, "blackrhino_resource_richness.tif", overwrite = TRUE)

FRRB = ggplot()+
  geom_spatraster(data = resultB)+
  scale_fill_gradientn(colours = hcl.colors(5, "Inferno"),
                       name = "Resource types",
                       breaks = 1:5,
                       limits = c(1, 5),
                       na.value = "transparent"
                       ) +

  annotation_scale(location = "bl", width_hint = 0.3) +
  annotation_north_arrow(location = "tl", which_north = "true",
                         style = north_arrow_fancy_orienteering()) +
  theme_minimal() +
  labs(title = 'Diceros bicornis')+
  theme(plot.title = element_text(face = "italic", size = 10),
        legend.position = "none",
        axis.text = element_text(size = 7),
        panel.grid = element_line(colour = "grey90"))
FRRB

ggsave(FRRW, filename = 'plots/resource_richness_white.png', height = 5, width = 10, dpi = 300)
ggsave(FRRB, filename = 'plots/resource_richness_black.png', height = 5, width = 10, dpi = 300)


combination = FRRB / FRRW +
  plot_annotation(tag_levels ='a')
combination

ggsave(combination, filename = 'plots/richness_rasters.png', height = 10, width = 10, dpi = 600)

#layer importance ggplot==========================================
importance = read.csv('importance_10m_tuned.csv')

rownames(importance) = importance$Layer

gini_importance = importance %>%
  arrange(desc(MeanDecreaseGini)) %>%
  mutate(Layer = fct_reorder(Layer, MeanDecreaseGini)) %>%
  ggplot(aes(x = MeanDecreaseGini, y = Layer)) +
  geom_segment(aes(x = 0, xend = MeanDecreaseGini, yend = Layer),
               linetype = "dotted", color = "grey40") +
  geom_point(size = 3, color = "grey30") +
  theme_minimal() +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14))+
  labs(
    x = "Mean Decrease Gini",
    y = "Layer"
  )

accuracy_importance = importance %>%
  arrange(desc(MeanDecreaseAccuracy)) %>%
  mutate(Layer = fct_reorder(Layer, MeanDecreaseAccuracy)) %>%
  ggplot(aes(x = MeanDecreaseAccuracy, y = Layer)) +
  geom_segment(aes(x = 0, xend = MeanDecreaseAccuracy, yend = Layer),
               linetype = "dotted", color = "grey40") +
  geom_point(size = 3, color = "grey30") +
  theme_minimal() +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14))+
  labs(
    x = "Mean Decrease Accuracy",
    y = "Layer"
  )

accuracy_importance

ggsave(accuracy_importance, filename = 'plots/mean_accuracy_layer.png', height = 12, width = 6, dpi = 300)
importance_plots = accuracy_importance + gini_importance + plot_annotation(tag_levels = 'a')


ggsave(importance_plots, filename = 'plots/importance plots.png', height = 10, width = 12, dpi = 300)

freq_table = freq(Habitat_raster)

total_cells = sum(freq_table$count)

freq_table$percentage = (freq_table$count / total_cells) * 100

freq_table = as.data.frame(freq_table)
write.csv(freq_table, 'csv/occurance_habitat_types.csv')


#habitat type richness freq=====================================

richness_no0 = classify(richness_100m, cbind(0, NA))

summary(richness_no0)

freq_table = freq(richness_no0)

total_cells = sum(freq_table$count)

freq_table$percentage = (freq_table$count / total_cells) * 100

freq_table = as.data.frame(freq_table)
write.csv(freq_table, 'csv/occurance_richness_habitat.csv')

WRR = rast('whiterhino_resource_richness.tif')
BRR = rast('blackrhino_resource_richness.tif')

freq_table = freq(WRR)

total_cells = sum(freq_table$count)

freq_table$percentage = (freq_table$count / total_cells) * 100

freq_table = as.data.frame(freq_table)
write.csv(freq_table, 'csv/oc_WRR.csv')


#Elevation map=========================================================
elevationmap = ggplot() +
  geom_spatraster(data = dvpr_topography, maxcell = ncell(dvpr_topography)) +
  scale_fill_gradientn(
    colors = c("#336600", "#70a800", "#c8b400", "#a07850", "#8b5e3c", "#ffffff"),
    na.value = "transparent",
    name = "Elevation (m)"
  )+
  theme_minimal()

ggsave(elevationmap, filename = 'plots/elevationmap.png', height = 5, width = 10, dpi = 300)

#Correlation matrix of bands======================================
vals = values(fulltile, na.rm = TRUE)
cor_matrix = cor(vals, method = "spearman")

png("correlation_matrix.png", width = 4000, height = 4000, res = 150)
corrplot(cor_matrix, method = "color", type = "upper",
         addCoef.col = "black", tl.col = "black", mar = c(0,0,1,0))
dev.off()



#habitat map
habitat_labels = c(
  "Bare soil"                            = "Bare soil",
  "Cartophractus alexandri communities"  = "Catophractes communities",
  "Deception valley grassland"           = "Deception valley grassland",
  "Mixed Acacia woodland"                = "Mixed Acacia woodland",
  "Sandveld shrubland"                   = "Sandveld shrubland",
  "Tall Terminalia pruinioides forest"   = "Terminalia forest",
  "Water"                                = "Water"
)

habplot = ggplot() +
  geom_spatraster(data = Habitat_raster, maxcell = ncell(Habitat_raster)) +
  scale_fill_manual(values = classified_colors,
                    na.value = "transparent",
                    na.translate = FALSE,
                    name = "Habitat type",
                    labels = habitat_labels) +
  theme_minimal(base_size = 13) +
  annotation_scale(location = "bl", width_hint = 0.3) +
  annotation_north_arrow(location = "tl", which_north = "true",
                         style = north_arrow_fancy_orienteering()) +
  theme(
    legend.position = "right",
    legend.key.size = unit(0.6, "cm"),
    legend.text = element_text(size = 9),
    plot.title = element_text(face = "bold"),
    axis.text = element_text(size = 7)
  )
habplot

ggsave("plots/habitat_map.png", plot = habplot, width = 9, height = 5, dpi = 600)



#importance plots alphaearth===========================================================
importance = read.csv('importance_2026-04_alphaearth_tuned.csv')

rownames(importance) = importance$Layer

gini_importance = importance %>%
  arrange(desc(MeanDecreaseGini)) %>%
  mutate(Layer = fct_reorder(Layer, MeanDecreaseGini)) %>%
  ggplot(aes(x = MeanDecreaseGini, y = Layer)) +
  geom_segment(aes(x = 0, xend = MeanDecreaseGini, yend = Layer),
               linetype = "dotted", color = "grey40") +
  geom_point(size = 3, color = "grey30") +
  theme_minimal() +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14))+
  labs(
    x = "Mean Decrease Gini",
    y = "Layer"
  )

accuracy_importance = importance %>%
  arrange(desc(MeanDecreaseAccuracy)) %>%
  mutate(Layer = fct_reorder(Layer, MeanDecreaseAccuracy)) %>%
  ggplot(aes(x = MeanDecreaseAccuracy, y = Layer)) +
  geom_segment(aes(x = 0, xend = MeanDecreaseAccuracy, yend = Layer),
               linetype = "dotted", color = "grey40") +
  geom_point(size = 3, color = "grey30") +
  theme_minimal() +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14))+
  labs(
    x = "Mean Decrease Accuracy",
    y = "Layer"
  )

accuracy_importance

ggsave(accuracy_importance, filename = 'plots/mean_accuracy_alphaearth.png', height = 12, width = 6, dpi = 300)
importance_plots = accuracy_importance + gini_importance + plot_annotation(tag_levels = 'a')


ggsave(importance_plots, filename = 'plots/importance_plots_alphaearth.png', height = 10, width = 12, dpi = 300)


#3m_sensitivity_analysis=========================================================================================
#planet
planet = rast("D:/Layers_classification/2026-04-03_DVPR_psscene_analytic_sr_udm2/composite.tif")
names(planet) = c('Blue planet', 'Green planet','Red planet', 'NIR planet')
planet


#GEDI to 3m
dir = "D:/Layers_classification/GEDI_L4D_Imputed_Waveforms_2455_2-20260324_112004"

files = list.files(dir, pattern = "\\.tif$", full.names = TRUE)

gedi_stack = rast(files)

names(gedi_stack) = c('agbd', 'cover_z_000', 'rh_010', 'rh_020','rh_030','rh_040','rh_050','rh_060','rh_070','rh_080','rh_090','rh_095','rh_098')

gedi_dvpr = crop(gedi_stack, dvpr_projected, mask = TRUE)
gedi_dvpr = resample(gedi_dvpr, planet, method = 'Bilinear')

#VI's
sent = resample(crop_sent_sept, planet, method = 'Bilinear')

Blue = sent$B02
Green = sent$B03
Red = sent$B04
NIR = sent$B08
SWIR = sent$B11
ARVI = ARVI(Blue, Red, Green)
AVI = AVI(NIR, Red)
BSI = BSI(SWIR, Red, NIR, Blue)
DVI = DVI(NIR, Red)
EVI = EVI(NIR, Red, Blue)
GCI = GCI(NIR, Green)
GLI = GLI(Green, Red, Blue)
GNDVI = GNDVI(NIR, Green)
MSAVI = MSAVI(NIR, Red)
NDMI = NDMI(NIR, SWIR)
NDVI = NDVI(NIR, Red)
NDWI = NDWI(Green, NIR)
RVI = RVI(NIR, Red)
SAVI = SAVI(NIR, Red, 0.5)
SI = SI(Blue, Green, Red)
VARI = VARI(Green, Red, Blue)
beepr::beep(3)

vegetation_indices = c(ARVI, BSI, DVI, EVI, GCI, GLI, GNDVI, MSAVI,
                       NDMI, NDVI, NDWI, RVI, SAVI, VARI)
vv_april = resample(vv_april, planet, method ='bilinear')
vh_april = resample(vh_april, planet, method = 'bilinear')

names(vegetation_indices) = c('ARVI', 'BSI', 'DVI', 'EVI', 'GCI', 'GLI', 
                              'GNDVI', 'MSAVI', 'NDMI', 'NDVI', 'NDWI', 'RVI',
                              'SAVI', 'VARI')
total = c(planet, sent, vv_april, vh_april, gedi_dvpr, vegetation_indices)
beepr::beep(3)
writeRaster(total, filename = 'D:/Layers_classification/all_rasters_randomForest.tiff')
all_raster = rast('D:/Layers_classification/all_rasters_randomForest.tiff')

#TRAIN CLASSIFIER----------------------------------------------------------
trainingsamples = vect('full_training_samples_2026-04.shp')
trainingsamples$ID = 1:nrow(trainingsamples)
trainingsamples_projected = project(trainingsamples, crs(all_raster))

pixel_values = terra::extract(all_raster, trainingsamples_projected, na.rm = TRUE)

pixel_values$Classname = trainingsamples_projected$Classname[pixel_values$ID]
pixel_values$Classvalue = trainingsamples_projected$Classvalue[pixel_values$ID]

pixel_values = na.omit(pixel_values)

set.seed(2507)

n = nrow(pixel_values)

sampleseventy = createDataPartition(pixel_values$Classname, p = 0.7, list = FALSE)
train_data = pixel_values[sampleseventy,]
valid_data = pixel_values[-sampleseventy,]

exclude_cols = c("ID", "Classname", "Classvalue")
pred_cols = names(pixel_values)[!names(pixel_values) %in% exclude_cols]

rf_model = randomForest(
  x = train_data[, pred_cols],
  y = as.factor(train_data$Classname),
  importance = TRUE,
  ntree = 500
)
beepr::beep(3)

predictions = predict(rf_model, newdata = valid_data[, pred_cols])

conf_matrix = confusionMatrix(
  data      = predictions,
  reference = as.factor(valid_data$Classname)
)


conf_overall = as.data.frame(conf_matrix$overall)
conf_byclass = as.data.frame(conf_matrix$byClass)
conf_table   = as.data.frame(conf_matrix$table)

write.csv(conf_overall, "csv/confusion_overall_3m_fun_mean.csv")
write.csv(conf_byclass, "csv/confusion_byclass_3m_fun_mean.csv")
write.csv(conf_table,   "csv/confusion_matrix_3m_fun_mean.csv")

#variable importance------------------------------------
importance_df = as.data.frame(importance(rf_model))
importance_df$Layer = rownames(importance_df)

p_importance = importance_df %>%
  arrange(desc(MeanDecreaseGini)) %>%
  mutate(Layer = fct_reorder(Layer, MeanDecreaseGini)) %>%
  ggplot(aes(x = MeanDecreaseGini, y = Layer)) +
  geom_col(fill = "#3498db") +
  theme_minimal() +
  labs(
    title = "Variable Importance",
    x     = "Layer",
    y     = "Mean Decrease Gini"
  )

ggsave(p_importance, filename = 'plots/gini_importance_rf_3m_fun_mean.png', height = 10, width = 5, dpi = 300)

write.csv(importance_df, "importance_2026-04_3m_fun_mean.csv", row.names = FALSE)


#classify raster-------------------------------------
classified_raster = predict(all_raster, rf_model, type = "response", na.rm = TRUE)

writeRaster(classified_raster, 'classified_raster_2026-04_3m_fun_mean.tif')

classified_raster = rast('classified_raster_2026-04_3m_fun_mean.tif')
#plotting

latlon_classified = project(classified_raster, crs(dvpr_boundary))

classified_df = as.data.frame(latlon_classified, xy = TRUE)

c_plot = ggplot(classified_df, aes(x = x, y = y, fill = class)) +
  geom_raster() +
  scale_fill_manual(values = classified_colors)+
  coord_equal() +
  theme_light() +
  labs(fill = "Class", x = "Longitude (°)", y = "Latitude (°)") +
  theme(legend.position = "right")+
  annotation_north_arrow(location = 'tl', style = north_arrow_nautical, height = unit(1, 'cm'), width = unit(1, 'cm'))

ggsave(c_plot, filename = 'plots/classified_plot_2026-04_3m_fun_mean.png', width = 10, height = 5, dpi = 200)

beepr::beep(3)


