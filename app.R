# =========================================================
# app.R – SpectroClass COMBINADO (Binario) – N entrenamientos
#  - Entrena 1 modelo combinado (PCA global + Logit global)
#  - Clases SIEMPRE binario: cultivo vs maleza
#  - Aplica modelo a nuevos rasters y genera outputs + grids
# =========================================================

options(shiny.maxRequestSize = 2 * 1024^3)

library(shiny)
library(dplyr)
library(purrr)
library(stringr)
library(tibble)
library(tidyr)
library(ggplot2)
library(readr)
library(terra)
library(sf)

`%||%` <- function(a, b) if (is.null(a)) b else a

# --------------------------
# Utils
# --------------------------
ensure_dir <- function(path) {
  if (is.null(path) || !nzchar(path)) return(tempdir())
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
  path
}

slugify <- function(x) {
  x <- trimws(as.character(x %||% ""))
  x <- iconv(x, from = "", to = "ASCII//TRANSLIT")
  x <- tolower(x)
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  if (!nzchar(x)) "sin_nombre" else x
}

flatten_paths <- function(x) {
  out <- c()
  add <- function(v) {
    if (is.null(v)) return()
    if (is.list(v)) {
      for (i in v) add(i)
    } else if (is.character(v)) {
      out <<- c(out, v)
    }
  }
  add(x)
  out <- unique(out[file.exists(out)])
  out
}

resolve_rois_path <- function(uploaded_path, uploaded_name) {
  ext <- tolower(tools::file_ext(uploaded_name))
  if (ext %in% c("gpkg", "shp")) return(uploaded_path)
  if (ext == "zip") {
    td <- tempfile("rois_unzip_")
    dir.create(td, recursive = TRUE)
    utils::unzip(uploaded_path, exdir = td)
    shp  <- list.files(td, pattern = "\\.shp$",  full.names = TRUE, recursive = TRUE)
    gpkg <- list.files(td, pattern = "\\.gpkg$", full.names = TRUE, recursive = TRUE)
    if (length(gpkg)) return(gpkg[1])
    if (length(shp))  return(shp[1])
    stop("ZIP no contiene .gpkg ni .shp.")
  }
  stop("Formato de ROIs no soportado. Use .gpkg, .shp o .zip (shapefile).")
}

# --------------------------
# Mapeo binario de clases
# --------------------------
parse_patterns <- function(x) {
  x <- trimws(x %||% "")
  if (!nzchar(x)) return(character(0))
  # separa por coma
  parts <- trimws(unlist(strsplit(x, ",")))
  parts <- parts[nzchar(parts)]
  parts
}

map_to_binary <- function(labels, crop_patterns, weed_patterns) {
  # labels: vector character (clase original)
  lab <- tolower(trimws(as.character(labels)))
  is_crop <- rep(FALSE, length(lab))
  is_weed <- rep(FALSE, length(lab))
  
  if (length(crop_patterns)) {
    for (p in crop_patterns) is_crop <- is_crop | str_detect(lab, regex(p, ignore_case = TRUE))
  }
  if (length(weed_patterns)) {
    for (p in weed_patterns) is_weed <- is_weed | str_detect(lab, regex(p, ignore_case = TRUE))
  }
  
  # si ambos true, prioriza maleza (más conservador)
  out <- rep(NA_character_, length(lab))
  out[is_crop & !is_weed] <- "cultivo"
  out[is_weed]            <- "maleza"
  out
}

detect_class_column <- function(df_attrs) {
  nms <- names(df_attrs)
  cand <- nms[tolower(nms) %in% c("clase","class","grupo","tipo","categoria","category")]
  if (length(cand) == 0) return(NULL)
  cand[1]
}

# --------------------------
# Grids por umbral
# --------------------------
make_grid_umbral <- function(prop_r, umbral, out_dir, sufijo = NULL) {
  if (is.null(sufijo)) sufijo <- gsub("\\.", "p", sprintf("%.2f", umbral))
  r_bin <- (prop_r >= umbral) * 1
  names(r_bin) <- "maleza"
  
  grid   <- terra::as.polygons(r_bin, values = TRUE, dissolve = FALSE)
  grid_1 <- grid[grid$maleza == 1, ]
  
  grid_sf   <- sf::st_as_sf(grid)
  grid_1_sf <- sf::st_as_sf(grid_1)
  
  f_all <- file.path(out_dir, paste0("grid_1m_maleza_0_1_umbral_", sufijo, ".gpkg"))
  f_1   <- file.path(out_dir, paste0("grid_1m_maleza_1_umbral_", sufijo, ".gpkg"))
  
  sf::st_write(grid_sf,   f_all, delete_dsn = TRUE, quiet = TRUE)
  sf::st_write(grid_1_sf, f_1,   delete_dsn = TRUE, quiet = TRUE)
  
  list(all = f_all, ones = f_1)
}

# --------------------------
# Entrenamiento COMBINADO
# --------------------------
read_training_bundle <- function(b1, b2, b3, rois_up, band_names, crop_patterns, weed_patterns) {
  # b1,b2,b3: list(datapath,name)
  # rois_up: list(datapath,name)
  # band_names: c("B1name","B2name","B3name")
  
  stopifnot(length(band_names) == 3)
  
  rois_path <- resolve_rois_path(rois_up$datapath, rois_up$name)
  rois <- sf::st_read(rois_path, quiet = TRUE)
  
  # Raster stack (alinear a banda 3 como referencia)
  ref <- terra::rast(b3$datapath)
  r1  <- terra::resample(terra::rast(b1$datapath), ref, method = "bilinear")
  r2  <- terra::resample(terra::rast(b2$datapath), ref, method = "bilinear")
  r3  <- terra::rast(b3$datapath)
  
  s <- c(r1, r2, r3)
  names(s) <- band_names
  
  # CRS
  crs_target <- sf::st_crs(terra::crs(ref))
  if (!identical(sf::st_crs(rois), crs_target)) {
    rois <- sf::st_transform(rois, crs_target)
  }
  
  attrs <- rois %>% sf::st_drop_geometry() %>% as_tibble()
  
  class_col <- detect_class_column(attrs)
  if (is.null(class_col)) {
    stop("No encontré columna de clase en ROIs (clase/class/grupo/tipo/categoria).")
  }
  
  cls_raw <- as.character(attrs[[class_col]])
  cls_bin <- map_to_binary(cls_raw, crop_patterns = crop_patterns, weed_patterns = weed_patterns)
  
  rois$clase_bin <- cls_bin
  
  # filtra solo las dos clases binarias
  rois_ok <- rois %>% filter(!is.na(clase_bin))
  if (nrow(rois_ok) < 2) stop("ROIs: no quedaron polígonos válidos luego del mapeo binario (cultivo/maleza).")
  
  list(stack = s, ref = ref, rois = rois_ok)
}

count_nonNA <- function(r) {
  # cuenta celdas no-NA
  as.numeric(terra::global(!is.na(r), "sum", na.rm = TRUE)[1,1])
}

sample_masked <- function(stack, mask_r, size) {
  # stack: SpatRaster con 3 bandas
  # mask_r: raster con NA afuera
  # size: int
  if (size <= 0) return(tibble())
  s2 <- terra::mask(stack, mask_r)
  # as.df=TRUE devuelve df con columnas de bandas
  df <- tryCatch(
    terra::spatSample(s2, size = size, method = "random",
                      na.rm = TRUE, as.df = TRUE, replace = FALSE),
    error = function(e) {
      # si no hay suficientes celdas, intentar con replace=TRUE
      tryCatch(
        terra::spatSample(s2, size = size, method = "random",
                          na.rm = TRUE, as.df = TRUE, replace = TRUE),
        error = function(e2) tibble()
      )
    }
  )
  as_tibble(df)
}

train_combined_model <- function(trainings,
                                 band_names,
                                 # muestreo PCA
                                 pca_sample_per_training = 30000,
                                 # muestreo logística
                                 pix_per_class_per_training = 20000,
                                 thr = 0.5,
                                 fact_agg = 27,
                                 umbrales = c(0.20),
                                 out_dir = tempdir(),
                                 model_name = "modelo_combinado",
                                 append_bank = TRUE) {
  
  out_dir <- ensure_dir(out_dir)
  
  # 1) PCA global: juntar muestras de todos los entrenamientos
  pca_samples <- map2_dfr(trainings, seq_along(trainings), function(tr, i) {
    s <- tr$stack
    n <- min(pca_sample_per_training, terra::ncell(s))
    set.seed(100 + i)
    df <- terra::spatSample(s, size = n, method = "random", na.rm = TRUE, as.df = TRUE) %>% as_tibble()
    df$training_id <- i
    df
  })
  
  validate_df <- function(df) {
    df <- df %>% select(all_of(band_names)) %>% drop_na()
    if (nrow(df) < 50) stop("Muy pocos datos para PCA.")
    df
  }
  
  Xp <- validate_df(pca_samples)
  Xp_m <- as.matrix(Xp[, band_names, drop = FALSE])
  
  pca <- stats::prcomp(Xp_m, center = TRUE, scale. = TRUE)
  
  # 2) Dataset para logística (balanceado por clase y por entrenamiento)
  train_pix_all <- map2_dfr(trainings, seq_along(trainings), function(tr, i) {
    s <- tr$stack
    rois <- tr$rois
    
    # rasteriza ROIs a binario en el raster de referencia
    v <- terra::vect(rois)
    
    # campo binario
    rois$bin <- ifelse(rois$clase_bin == "maleza", 1, 0)
    v2 <- terra::vect(rois)
    
    # raster bin
    rbin <- terra::rasterize(v2, tr$ref, field = "bin", background = NA, touches = TRUE)
    
    # máscaras por clase
    m0 <- rbin; m0[m0 != 0] <- NA  # cultivo
    m1 <- rbin; m1[m1 != 1] <- NA  # maleza
    
    n0_av <- count_nonNA(m0)
    n1_av <- count_nonNA(m1)
    
    n0 <- min(pix_per_class_per_training, n0_av)
    n1 <- min(pix_per_class_per_training, n1_av)
    
    df0 <- sample_masked(s, m0, n0)
    df1 <- sample_masked(s, m1, n1)
    
    if (nrow(df0) > 0) df0$clase_bin <- "cultivo"
    if (nrow(df1) > 0) df1$clase_bin <- "maleza"
    
    df <- bind_rows(df0, df1) %>%
      mutate(training_id = i) %>%
      select(training_id, all_of(band_names), clase_bin) %>%
      drop_na()
    
    df
  })
  
  if (nrow(train_pix_all) < 200) stop("Muy pocos píxeles de entrenamiento total (revisa ROIs / mapeo / muestreo).")
  
  train_pix_all$clase_bin <- factor(train_pix_all$clase_bin, levels = c("cultivo","maleza"))
  
  # 3) Proyección a PCs y logística global
  PCs <- predict(pca, newdata = as.matrix(train_pix_all[, band_names, drop = FALSE]))
  pcs_df <- as_tibble(PCs[, 1:3, drop = FALSE])
  train_dat <- bind_cols(train_pix_all %>% select(training_id, clase_bin), pcs_df)
  
  # hold-out estratificado simple (20%)
  set.seed(999)
  idx <- seq_len(nrow(train_dat))
  # sample por clase
  test_idx <- train_dat %>%
    mutate(.i = idx) %>%
    group_by(clase_bin) %>%
    slice_sample(prop = 0.20) %>%
    pull(.i)
  
  test_dat  <- train_dat[test_idx, ]
  train_fit <- train_dat[-test_idx, ]
  
  mod_logit <- glm(clase_bin ~ PC1 + PC2 + PC3, data = train_fit, family = binomial())
  
  phat <- predict(mod_logit, newdata = test_dat, type = "response")
  pred <- ifelse(phat > thr, "maleza", "cultivo")
  cm   <- table(Real = test_dat$clase_bin, Pred = factor(pred, levels = c("cultivo","maleza")))
  acc  <- mean(pred == as.character(test_dat$clase_bin))
  
  # 4) Outputs
  stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  tag   <- paste0(slugify(model_name), "_", stamp)
  
  model_rds <- file.path(out_dir, paste0("modelo_COMBINADO_PCA_LOGIT_PC123_", tag, ".rds"))
  bank_rds  <- file.path(out_dir, "model_bank.rds")
  
  # Figura PC1 vs PC2
  p_pc <- ggplot(train_dat, aes(PC1, PC2, color = clase_bin)) +
    geom_point(alpha = 0.5, size = 1.2) +
    stat_ellipse(level = 0.95, linetype = 2) +
    coord_equal() +
    theme_minimal(base_size = 14) +
    labs(title = "Modelo combinado: PC1 vs PC2 (píxeles de entrenamiento)",
         subtitle = paste0("Entrenamientos: ", length(trainings),
                           " | Bandas: ", paste(band_names, collapse = " + ")),
         color = "Clase")
  
  fig_pc_png <- file.path(out_dir, paste0("Fig_PC1_PC2_COMBINADO_", tag, ".png"))
  ggsave(fig_pc_png, p_pc, width = 8.5, height = 6, dpi = 300, bg = "white")
  
  # CSV entrenamiento en PCs
  train_csv <- file.path(out_dir, paste0("train_pix_PC123_COMBINADO_", tag, ".csv"))
  write_csv(train_dat, train_csv)
  
  # Coeficientes
  coef_df <- tibble(term = names(coef(mod_logit)), estimate = as.numeric(coef(mod_logit)))
  coef_csv <- file.path(out_dir, paste0("coef_logit_COMBINADO_", tag, ".csv"))
  write_csv(coef_df, coef_csv)
  
  # Reporte
  rep_txt <- file.path(out_dir, paste0("REPORTE_COMBINADO_", tag, ".txt"))
  cat(
    "SpectroClass – MODELO COMBINADO (BINARIO)\n",
    "Fecha/hora: ", as.character(Sys.time()), "\n",
    "Entrenamientos: ", length(trainings), "\n",
    "Bandas: ", paste(band_names, collapse = " + "), "\n",
    "thr: ", thr, "\n",
    "fact_agg: ", fact_agg, "\n",
    "umbrales: ", paste(umbrales, collapse = ", "), "\n\n",
    "Matriz de confusión (hold-out 20%):\n",
    capture.output(print(cm)), "\n\n",
    "Exactitud hold-out: ", round(acc * 100, 2), "%\n\n",
    "Archivos:\n",
    paste0(" - ", basename(c(model_rds, train_csv, coef_csv, fig_pc_png))), "\n",
    file = rep_txt
  )
  
  model_obj <- list(
    version   = "SpectroClass_COMBINED_v1",
    created   = Sys.time(),
    name      = model_name,
    tag       = tag,
    
    # bandas (nombres)
    bands     = band_names,
    
    # objetos entrenados
    pca       = pca,
    logit_pix = mod_logit,
    
    # parámetros
    thr       = thr,
    fact_agg  = as.integer(fact_agg),
    umbrales  = as.numeric(umbrales),
    
    # diagnóstico
    cm_holdout   = cm,
    acc_holdout  = acc
  )
  
  saveRDS(model_obj, model_rds)
  
  # Bank (guardar sin perder anteriores)
  if (isTRUE(append_bank)) {
    bank <- list()
    if (file.exists(bank_rds)) {
      bank <- tryCatch(readRDS(bank_rds), error = function(e) list())
      if (!is.list(bank)) bank <- list()
    }
    bank[[tag]] <- model_obj
    saveRDS(bank, bank_rds)
  }
  
  list(
    model_rds = model_rds,
    bank_rds  = if (file.exists(bank_rds)) bank_rds else NULL,
    tag = tag,
    cm = cm,
    acc = acc,
    files = list(
      model_rds = model_rds,
      bank_rds  = if (file.exists(bank_rds)) bank_rds else NULL,
      train_csv = train_csv,
      coef_csv  = coef_csv,
      fig_pc_png = fig_pc_png,
      report_txt = rep_txt
    )
  )
}

# --------------------------
# Aplicar modelo .rds
# --------------------------
apply_model_rds_pipeline <- function(model_obj,
                                     b1_path, b2_path, b3_path,
                                     out_dir = tempdir(),
                                     thr_override = NA_real_,
                                     fact_agg_override = NA_integer_,
                                     umbrales_override = NULL) {
  
  out_dir <- ensure_dir(out_dir)
  
  band_names <- model_obj$bands %||% c("Band1","Band2","Band3")
  
  thr <- if (is.finite(thr_override)) thr_override else (model_obj$thr %||% 0.5)
  fact_agg <- if (!is.na(fact_agg_override) && is.finite(fact_agg_override) && fact_agg_override >= 1) {
    as.integer(fact_agg_override)
  } else {
    as.integer(model_obj$fact_agg %||% 27L)
  }
  
  umbrales <- umbrales_override
  if (is.null(umbrales) || !length(umbrales)) umbrales <- model_obj$umbrales %||% c(0.20)
  umbrales <- sort(unique(as.numeric(umbrales)))
  
  # Stack y alineación (b3 como ref)
  ref <- terra::rast(b3_path)
  r1  <- terra::resample(terra::rast(b1_path), ref, "bilinear")
  r2  <- terra::resample(terra::rast(b2_path), ref, "bilinear")
  r3  <- terra::rast(b3_path)
  
  s <- c(r1, r2, r3)
  names(s) <- band_names
  
  # PCs
  pcs <- terra::predict(s, model_obj$pca, index = 1:3, overwrite = TRUE)
  names(pcs) <- c("PC1","PC2","PC3")
  
  wopt <- list(
    filetype = "GTiff", datatype = "FLT4S",
    gdal = c("COMPRESS=LZW","PREDICTOR=2","TILED=YES","BIGTIFF=YES")
  )
  
  pc1_path <- file.path(out_dir, "PC1.tif")
  pc2_path <- file.path(out_dir, "PC2.tif")
  pc3_path <- file.path(out_dir, "PC3.tif")
  terra::writeRaster(pcs[[1]], pc1_path, overwrite = TRUE, wopt = wopt)
  terra::writeRaster(pcs[[2]], pc2_path, overwrite = TRUE, wopt = wopt)
  terra::writeRaster(pcs[[3]], pc3_path, overwrite = TRUE, wopt = wopt)
  
  # Probabilidad
  prob_path <- file.path(out_dir, "prob_maleza_PC123.tif")
  prob_rast <- terra::predict(pcs, model_obj$logit_pix, type = "response",
                              na.rm = TRUE, filename = prob_path, overwrite = TRUE)
  
  # Clasificación
  clas_path <- file.path(out_dir, "clas_0_1_PC123.tif")
  class_map <- (prob_rast > thr) * 1
  terra::writeRaster(class_map, clas_path, overwrite = TRUE)
  
  # Proporción agregada (p.ej. ~1 m)
  prop_path <- file.path(out_dir, "prop_maleza_agg.tif")
  prop_r <- terra::aggregate(class_map, fact = fact_agg, fun = mean, na.rm = TRUE)
  names(prop_r) <- "prop_maleza"
  terra::writeRaster(prop_r, prop_path, overwrite = TRUE)
  
  # Grids
  grid_files <- list()
  for (u in umbrales) {
    suf <- gsub("\\.", "p", sprintf("%.2f", u))
    grid_files[[suf]] <- make_grid_umbral(prop_r, umbral = u, out_dir = out_dir, sufijo = suf)
  }
  
  list(
    thr = thr,
    fact_agg = fact_agg,
    umbrales = umbrales,
    files = list(
      prob_rast = prob_path,
      clas_0_1  = clas_path,
      prop_agg  = prop_path,
      PC1 = pc1_path, PC2 = pc2_path, PC3 = pc3_path,
      grids = grid_files
    )
  )
}

# =========================================================
# UI
# =========================================================
ui <- navbarPage(
  "SpectroClass – Modelo combinado (binario)",
  tabPanel(
    "A) Entrenar (N entrenamientos)",
    sidebarLayout(
      sidebarPanel(
        textInput("out_dir_train", "Carpeta de salida (out_dir)", value = ""),
        hr(),
        h4("Bandas (solo nombres + orden)"),
        helpText("Cargá los .tif respetando este orden. No importa cómo se llamen los archivos."),
        textInput("band1_name", "Nombre Banda 1", value = "NIR"),
        textInput("band2_name", "Nombre Banda 2", value = "Green"),
        textInput("band3_name", "Nombre Banda 3", value = "RedEdge"),
        hr(),
        h4("Mapeo binario (desde ROIs)"),
        helpText("Escribí patrones separados por coma. Pueden ser palabras o regex. Ej: 'cultivo,crop,pineapple' / 'maleza,weed,asystasia'"),
        textInput("pat_crop", "Patrones = CULTIVO", value = "cultivo,crop"),
        textInput("pat_weed", "Patrones = MALEZA",  value = "maleza,weed"),
        hr(),
        numericInput("n_train", "Cantidad de entrenamientos", value = 2, min = 1, step = 1),
        uiOutput("train_ui"),
        hr(),
        h4("Parámetros"),
        numericInput("pca_samp", "Muestra PCA por entrenamiento (píxeles)", value = 30000, min = 2000, step = 5000),
        numericInput("pix_per_class", "Píxeles por clase y entrenamiento (logística)", value = 20000, min = 2000, step = 5000),
        numericInput("thr", "Umbral probabilidad (thr)", value = 0.5, min = 0.1, max = 0.9, step = 0.05),
        numericInput("target_m", "Tamaño objetivo (m) para agregación", value = 1.0, min = 0.2, step = 0.1),
        helpText("fact_agg se calcula como round(target_m / pixel_size_m)."),
        checkboxInput("u005", "Grid umbral 0.05", FALSE),
        checkboxInput("u020", "Grid umbral 0.20", TRUE),
        checkboxInput("u050", "Grid umbral 0.50", FALSE),
        hr(),
        textInput("model_name", "Nombre del modelo combinado", value = "modelo_combinado"),
        checkboxInput("append_bank", "Guardar también en model_bank.rds (sin perder anteriores)", TRUE),
        actionButton("btn_train", "Entrenar modelo combinado"),
        hr(),
        downloadButton("dl_model", "Descargar modelo (.rds)"),
        br(), br(),
        downloadButton("dl_zip_train", "Descargar paquete (ZIP)")
      ),
      mainPanel(
        h4("Resumen"),
        verbatimTextOutput("train_summary"),
        hr(),
        h4("Matriz de confusión (hold-out 20%)"),
        verbatimTextOutput("train_cm"),
        h4("Exactitud hold-out"),
        verbatimTextOutput("train_acc"),
        hr(),
        h4("Archivos generados"),
        verbatimTextOutput("train_files")
      )
    )
  ),
  
  tabPanel(
    "B) Aplicar modelo (a nuevos rasters)",
    sidebarLayout(
      sidebarPanel(
        textInput("out_dir_apply", "Carpeta de salida (out_dir)", value = ""),
        radioButtons("apply_source", "Fuente del modelo:",
                     choices = c("Cargar modelo .rds" = "rds",
                                 "Cargar bank (.rds) y escoger" = "bank"),
                     selected = "rds"),
        conditionalPanel(
          condition = "input.apply_source == 'rds'",
          fileInput("model_rds_up", "Modelo (.rds)", accept = ".rds")
        ),
        conditionalPanel(
          condition = "input.apply_source == 'bank'",
          fileInput("bank_up", "Bank (.rds)", accept = ".rds"),
          uiOutput("bank_pick_ui")
        ),
        hr(),
        fileInput("a_b1", "Banda 1 (.tif)", accept = ".tif"),
        fileInput("a_b2", "Banda 2 (.tif)", accept = ".tif"),
        fileInput("a_b3", "Banda 3 (.tif) – referencia", accept = ".tif"),
        hr(),
        checkboxInput("ov_thr", "Sobrescribir thr", FALSE),
        numericInput("thr2", "thr", value = 0.5, min = 0.1, max = 0.9, step = 0.05),
        checkboxInput("ov_fact", "Sobrescribir fact_agg", FALSE),
        numericInput("fact2", "fact_agg", value = 27, min = 1, step = 1),
        checkboxInput("au005", "Grid umbral 0.05", FALSE),
        checkboxInput("au020", "Grid umbral 0.20", TRUE),
        checkboxInput("au050", "Grid umbral 0.50", FALSE),
        actionButton("btn_apply", "Aplicar modelo"),
        hr(),
        downloadButton("dl_zip_apply", "Descargar outputs (ZIP)")
      ),
      mainPanel(
        h4("Parámetros usados"),
        verbatimTextOutput("apply_params"),
        hr(),
        h4("Archivos generados"),
        verbatimTextOutput("apply_files")
      )
    )
  )
)

# =========================================================
# SERVER
# =========================================================
server <- function(input, output, session) {
  
  output$train_ui <- renderUI({
    n <- input$n_train
    req(n)
    
    tagList(
      lapply(seq_len(n), function(i) {
        wellPanel(
          h4(paste("Entrenamiento", i)),
          fileInput(paste0("t", i, "_b1"), "Banda 1 (.tif)", accept = ".tif"),
          fileInput(paste0("t", i, "_b2"), "Banda 2 (.tif)", accept = ".tif"),
          fileInput(paste0("t", i, "_b3"), "Banda 3 (.tif)", accept = ".tif"),
          fileInput(paste0("t", i, "_rois"), "ROIs (gpkg / shp / zip)", accept = c(".gpkg",".shp",".zip"))
        )
      })
    )
  })
  
  # -------------------------
  # Entrenar
  # -------------------------
  train_res <- eventReactive(input$btn_train, {
    
    out_dir <- ensure_dir(input$out_dir_train)
    
    band_names <- c(
      trimws(input$band1_name %||% "Band1"),
      trimws(input$band2_name %||% "Band2"),
      trimws(input$band3_name %||% "Band3")
    )
    band_names[!nzchar(band_names)] <- c("Band1","Band2","Band3")[!nzchar(band_names)]
    if (any(duplicated(band_names))) stop("Los nombres de bandas no pueden repetirse (Band1/Band2/Band3 deben ser únicos).")
    
    crop_patterns <- parse_patterns(input$pat_crop)
    weed_patterns <- parse_patterns(input$pat_weed)
    
    n <- input$n_train
    trainings <- vector("list", n)
    
    # para recomendar fact_agg a partir del primer raster
    px_size_m <- NA_real_
    
    for (i in seq_len(n)) {
      b1 <- input[[paste0("t", i, "_b1")]]
      b2 <- input[[paste0("t", i, "_b2")]]
      b3 <- input[[paste0("t", i, "_b3")]]
      ro <- input[[paste0("t", i, "_rois")]]
      
      req(b1, b2, b3, ro)
      
      trainings[[i]] <- read_training_bundle(
        b1 = list(datapath = b1$datapath, name = b1$name),
        b2 = list(datapath = b2$datapath, name = b2$name),
        b3 = list(datapath = b3$datapath, name = b3$name),
        rois_up = list(datapath = ro$datapath, name = ro$name),
        band_names = band_names,
        crop_patterns = crop_patterns,
        weed_patterns = weed_patterns
      )
      
      if (i == 1) {
        rr <- terra::res(trainings[[i]]$ref)
        px_size_m <- abs(rr[1])
      }
    }
    
    # fact_agg recomendado por target_m
    fact_agg <- if (is.finite(px_size_m) && px_size_m > 0) {
      max(1, as.integer(round(as.numeric(input$target_m) / px_size_m)))
    } else {
      27L
    }
    
    umbs <- c()
    if (isTRUE(input$u005)) umbs <- c(umbs, 0.05)
    if (isTRUE(input$u020)) umbs <- c(umbs, 0.20)
    if (isTRUE(input$u050)) umbs <- c(umbs, 0.50)
    if (!length(umbs)) umbs <- 0.20
    
    res <- train_combined_model(
      trainings = trainings,
      band_names = band_names,
      pca_sample_per_training = input$pca_samp,
      pix_per_class_per_training = input$pix_per_class,
      thr = input$thr,
      fact_agg = fact_agg,
      umbrales = umbs,
      out_dir = out_dir,
      model_name = input$model_name,
      append_bank = isTRUE(input$append_bank)
    )
    
    res$meta <- list(
      out_dir = out_dir,
      band_names = band_names,
      px_size_m = px_size_m,
      fact_agg = fact_agg
    )
    res
  })
  
  output$train_summary <- renderPrint({
    req(train_res())
    r <- train_res()
    cat("Modelo combinado entrenado.\n\n")
    cat("Bandas: ", paste(r$meta$band_names, collapse = " + "), "\n")
    if (is.finite(r$meta$px_size_m)) cat("Tamaño de píxel aprox (m): ", r$meta$px_size_m, "\n")
    cat("fact_agg usado: ", r$meta$fact_agg, "\n")
    cat("thr: ", input$thr, "\n")
    cat("Tag: ", r$tag, "\n\n")
    cat("Modelo .rds:\n", r$model_rds, "\n")
    if (!is.null(r$bank_rds)) cat("Bank .rds:\n", r$bank_rds, "\n")
  })
  
  output$train_cm <- renderPrint({
    req(train_res())
    train_res()$cm
  })
  
  output$train_acc <- renderPrint({
    req(train_res())
    cat(round(train_res()$acc * 100, 2), "%\n")
  })
  
  output$train_files <- renderPrint({
    req(train_res())
    str(train_res()$files)
  })
  
  output$dl_model <- downloadHandler(
    filename = function() {
      req(train_res())
      basename(train_res()$model_rds)
    },
    content = function(file) {
      req(train_res())
      file.copy(train_res()$model_rds, file, overwrite = TRUE)
    }
  )
  
  output$dl_zip_train <- downloadHandler(
    filename = function() {
      req(train_res())
      paste0("Paquete_entrenamiento_COMBINADO_", train_res()$tag, ".zip")
    },
    content = function(file) {
      req(train_res())
      files <- flatten_paths(train_res()$files)
      validate(need(length(files) > 0, "No hay archivos para zip."))
      
      out_dir <- dirname(files[1])
      old <- getwd()
      setwd(out_dir)
      on.exit(setwd(old), add = TRUE)
      
      utils::zip(zipfile = file, files = basename(files))
    }
  )
  
  # -------------------------
  # Aplicar
  # -------------------------
  bank_obj <- reactive({
    req(input$apply_source == "bank")
    req(input$bank_up)
    b <- readRDS(input$bank_up$datapath)
    validate(need(is.list(b), "El bank no parece ser una lista de modelos."))
    b
  })
  
  output$bank_pick_ui <- renderUI({
    req(input$apply_source == "bank")
    b <- bank_obj()
    keys <- names(b)
    validate(need(length(keys) > 0, "El bank está vacío."))
    selectInput("bank_key", "Escoger modelo (tag)", choices = keys, selected = tail(keys, 1))
  })
  
  model_to_apply <- reactive({
    if (input$apply_source == "rds") {
      req(input$model_rds_up)
      readRDS(input$model_rds_up$datapath)
    } else {
      b <- bank_obj()
      req(input$bank_key)
      b[[input$bank_key]]
    }
  })
  
  apply_res <- eventReactive(input$btn_apply, {
    req(input$a_b1, input$a_b2, input$a_b3)
    m <- model_to_apply()
    
    out_dir <- ensure_dir(input$out_dir_apply)
    
    thr_override  <- if (isTRUE(input$ov_thr)) input$thr2 else NA_real_
    fact_override <- if (isTRUE(input$ov_fact)) as.integer(input$fact2) else NA_integer_
    
    umbs <- c()
    if (isTRUE(input$au005)) umbs <- c(umbs, 0.05)
    if (isTRUE(input$au020)) umbs <- c(umbs, 0.20)
    if (isTRUE(input$au050)) umbs <- c(umbs, 0.50)
    if (!length(umbs)) umbs <- NULL
    
    res <- apply_model_rds_pipeline(
      model_obj = m,
      b1_path = input$a_b1$datapath,
      b2_path = input$a_b2$datapath,
      b3_path = input$a_b3$datapath,
      out_dir = out_dir,
      thr_override = thr_override,
      fact_agg_override = fact_override,
      umbrales_override = umbs
    )
    
    res$out_dir <- out_dir
    res
  })
  
  output$apply_params <- renderPrint({
    req(apply_res())
    cat("thr usado: ", apply_res()$thr, "\n")
    cat("fact_agg usado: ", apply_res()$fact_agg, "\n")
    cat("umbrales: ", paste(apply_res()$umbrales, collapse = ", "), "\n")
  })
  
  output$apply_files <- renderPrint({
    req(apply_res())
    str(apply_res()$files)
  })
  
  output$dl_zip_apply <- downloadHandler(
    filename = function() {
      paste0("Outputs_aplicacion_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip")
    },
    content = function(file) {
      req(apply_res())
      files <- flatten_paths(apply_res()$files)
      validate(need(length(files) > 0, "No hay archivos para zip."))
      
      old <- getwd()
      setwd(apply_res()$out_dir)
      on.exit(setwd(old), add = TRUE)
      
      utils::zip(zipfile = file, files = basename(files))
    }
  )
}

shinyApp(ui, server)