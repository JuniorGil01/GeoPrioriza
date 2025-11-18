
#' Função para obter o fator R da USLE
#'
#' @param aoi A área de estudo a ser utilizada para o cálculo do fator R
#' @param year Ano utilizado para obtenção do raster de pluviosidade do projeto TerraClimate
#' @param target_crs Sistema de Coordenadas de Referência alvo. Padrão é South America Equal aoi Conic Albers (ESRI:102033)
#'
#' @returns Fator R da USLE
#' @export
#'
#' @examples
#'
#'
USLE.R <- function(aoi, year, target_crs = "ESRI:102033") {

  if (!(inherits(aoi, "SpatVector") || inherits(aoi, "SpatRaster"))) {
    stop("O objeto 'aoi' deve ser SpatVector ou SpatRaster.")
  }
  if (is.na(crs(aoi))) stop("Sem CRS definido.")
  if (inherits(try(crs(target_crs), silent = TRUE), "try-error")) stop("CRS alvo inválido.")

  if (!is.numeric(year) || any(year > as.numeric(format(Sys.Date(), "%Y")))) {
    stop("Ano inválido: deve ser numérico e não maior que o ano atual.")
  }

  if (crs(aoi) != target_crs) {
    aoi <- project(aoi, target_crs)
    message("Reprojetando aoi...")
  }

  temp_dir <- tempdir()
  on.exit({
    files_created <- list.files(temp_dir, full.names = TRUE, pattern = "tif$")
    unlink(files_created, recursive = TRUE, force = TRUE)
  }, add = TRUE)

  message("Baixando dados do TerraClimate dos solos (O arquivo é pesado, pode demorar um pouco)")

  dataTC <- downloadTerraClimate(temp_dir, "ppt", years = 2024, aoi)

  mes_list <- lapply(seq_len(nlyr(dataTC)), function(n) dataTC[[n]] / 30)
  names(mes_list) <- paste0("media_mes.", seq_along(mes_list))
  mes_list[["soma_media_anual"]] <- Reduce(`+`, mes_list)

  EIlist <- lapply(seq_along(mes_list), function(n) {
    67.355 * ((mes_list[[n]]^2) / (mes_list[["soma_media_anual"]]^0.85))
  })
  names(EIlist) <- paste0("EI_mes.", seq_along(EIlist))
  EIlist[["soma_EI"]] <- Reduce(`+`, EIlist)

  ALBERS <- project(EIlist[["soma_EI"]], target_crs, method = "bilinear")

  e <- ext(aoi)
  width <- e$xmax - e$xmin
  height <- e$ymax - e$ymin

  # Expande 5% para cada lado (se quiser)
  e_exp <- ext(
    e$xmin - 0.05 * width,
    e$xmax + 0.05 * width,
    e$ymin - 0.05 * height,
    e$ymax + 0.05 * height
  )

  # Template baseado na área
  r_template <- rast(e_exp, resolution = c(30, 30), crs = target_crs)
  R30 <- resample(ALBERS, r_template, method = "bilinear")
  # Recorta pela área
  R30 <- mask(R30, aoi)

  plot(R30)
  return(R30)
}


#' Função para obter o fator K da USLE
#'
#' @param aoi A área de estudo a ser utilizada para o cálculo do fator K
#' @param target_crs Sistema de Coordenadas de Referência alvo. Padrão é South America Equal aoi Conic Albers (ESRI:102033)
#' @param time Tempo para download do mapa de erodibilidade.
#'
#' @returns Fator K da USLE
#' @export
#'
#' @examples
#'
USLE.K <- function(aoi, target_crs = "ESRI:102033", time = 1200) {

  if (!(inherits(aoi, "SpatVector") || inherits(aoi, "SpatRaster"))) {
    stop("O objeto 'aoi' deve ser do tipo SpatVector ou SpatRaster.")
  }
  if (is.na(crs(aoi))) {
    stop("O objeto 'aoi' não possui CRS definido.")
  }

  tryCatch({
    crs(target_crs)
  }, error = function(e) {
    stop("CRS alvo inválido: ", e$message)
  })

  if (crs(aoi) != target_crs) {
    aoi <- project(aoi, target_crs)
    message("Reprojetando aoi...")
  }

  message("Baixando dados de erodibilidade dos solos (O arquivo é pesado, pode demorar um pouco)")

  temp_file <- file.path(tempdir(), "arquivo.zip")
  temp_dir <- tempdir()

  # Garante limpeza ao final
  on.exit({
    unlink(c(temp_file, list.files(temp_dir, full.names = TRUE)), recursive = TRUE, force = TRUE)
  }, add = TRUE)

  K.map <- "https://geoinfo.dados.embrapa.br/documents/6602/download"

  # Download e unzip
  options(timeout=time)
  download.file(solos.map, destfile = temp_file, mode = "wb", method = "libcurl")
  shp_files <- unzip(temp_file, exdir = temp_dir)
  shp_path <- shp_files[grepl("\\.gpkg$", shp_files)]
  if (length(shp_path) == 0) stop("Shapefile não encontrado.")

  e <- ext(aoi)

  # 2. Calcula largura e altura
  width <- e$xmax - e$xmin
  height <- e$ymax - e$ymin

  # 3. Expande 10% para cada lado
  e_exp <- ext(
    e$xmin - 0.05 * width,
    e$xmax + 0.05 * width,
    e$ymin - 0.05 * height,
    e$ymax + 0.05 * height
  )

  K <- terra::vect(shp_path)
  if(crs(solos) != target_crs) {
    solos <- project(solos, target_crs)
  }

  K$K_solos[K$K_solos == 0] <- 1e-7

  K <- terra::intersect(K, aoi)
  r_template <- rast(e_exp,
                     resolution = c(30, 30),
                     crs = target_crs)
  K_raster <- terra::rasterize(K,
                                   r_template,
                                   field = "K_Solos")

  plot(K_raster)
  return(K_raster)
}


#' Função para obter o fator LS da USLE
#'
#' @param aoi A área de estudo a ser utilizada para o cálculo do fator LS
#' @param MDE Modelo Digital de Elevação
#' @param target_crs Sistema de Coordenadas de Referência alvo. Padrão é South America Equal aoi Conic Albers (ESRI:102033)
#'
#' @returns Fator LS da USLE
#' @export
#'
#' @examples
USLE.LS <- function(aoi, MDE, target_crs = "ESRI:102033") {

  if (!(inherits(aoi, "SpatVector") || inherits(aoi, "SpatRaster"))) {
    stop("O objeto 'aoi' deve ser do tipo SpatVector ou SpatRaster.")
  }
  if (is.na(crs(aoi))) {
    stop("O objeto 'aoi' não possui CRS definido.")
  }

  tryCatch({
    crs(target_crs)
  }, error = function(e) {
    stop("CRS alvo inválido: ", e$message)
  })

  if (crs(MDE) != target_crs) {
    aoi <- project(MDE, target_crs, method = "near")
    message("Reprojetando MDE...")
  }

  if (crs(aoi) != target_crs) {
    aoi <- project(aoi, target_crs)
    message("Reprojetando aoi...")
  }

  dest.dir <- tempdir()
  writeRaster(MDE_proj, filename = file.path(dest.dir, "mde_proj.tif"), overwrite = TRUE)

  wbt_fill_depressions(file.path(dest.dir, "mde_proj.tif"),
                       output = file.path(dest.dir, "dem_fill.tif"))
  wbt_d8_flow_accumulation(file.path(dest.dir, "dem_fill.tif"),
                           output = file.path(dest.dir, "flow_acc.tif"))
  wbt_slope(dem = file.path(dest.dir, "dem_fill.tif"),
            output = file.path(dest.dir, "slope.tif"),
            units = "radians")

  flow_acc <- rast(file.path(dest.dir, "flow_acc.tif"))
  slope_rad <- rast(file.path(dest.dir, "slope.tif"))

  cell_size <- res(flow_acc)[1]
  cell_aoi <- cell_size^2

  lambda <- (flow_acc * cell_aoi) / cell_size

  m <- 0.4
  L_fact <- (lambda / 22.13)^m

  n <- 1.3
  S_fact <- (sin(slope_rad) / 0.0896)^n

  LS_fact <- L_fact * S_fact

  e <- ext(aoi)
  width <- e$xmax - e$xmin
  height <- e$ymax - e$ymin
  e_exp <- ext(e$xmin - 0.05 * width,
               e$xmax + 0.05 * width,
               e$ymin - 0.05 * height,
               e$ymax + 0.05 * height)

  template <- rast(e_exp, resolution = c(30, 30), crs = target_crs)
  raster_resampled <- resample(LS_fact, template, method = "bilinear")
  LS_fact1 <- mask(raster_resampled, aoi)

  # Limitar valores
  LS_fact1 <- clamp(LS_fact1, upper = 100)

  plot(LS_fact1)
  return(LS_fact1)
}



#' Função para obter o fator CP da USLE
#'
#' @param aoi A área de estudo a ser utilizada para o cálculo do fator CP
#' @param target_crs Sistema de Coordenadas de Referência alvo. Padrão é South America Equal aoi Conic Albers (ESRI:102033)
#'
#' @returns Fator CP da USLE
#' @export
#'
#' @examples
USLE.CP <- function(aoi, target_crs = "ESRI:102033") {

  if (!(inherits(aoi, "SpatVector") || inherits(aoi, "SpatRaster"))) {
    stop("O objeto 'aoi' deve ser do tipo SpatVector ou SpatRaster.")
  }
  if (is.na(crs(aoi))) {
    stop("O objeto 'aoi' não possui CRS definido.")
  }

  tryCatch({
    crs(target_crs)
  }, error = function(e) {
    stop("CRS alvo inválido: ", e$message)
  })

  if (crs(aoi) != target_crs) {
    aoi <- project(aoi, target_crs)
    message("Reprojetando aoi...")
  }

  message("Baixando dados de mosaico de uso e ocupação do solo do MapBiomas...")
  url_mapbiomas <- "https://storage.googleapis.com/mapbiomas-public/initiatives/brasil/collection_10/lulc/coverage/brazil_coverage_2024.tif"
  caminho_virtual <- paste0("/vsicurl/", url_mapbiomas)
  mapbiomas_nuvem <- rast(caminho_virtual)

  aoi_para_recorte <- terra::project(aoi, crs(mapbiomas_nuvem))

  uso_solo <- terra::crop(mapbiomas_nuvem, aoi_para_recorte) %>%
    terra::mask(aoi_para_recorte)

  matriz_reclass_cp <- matrix(c(
    3,  0.0004, # Formação Florestal
    4,  0.0007, # Formação Savânica
    9,  0.0004, # Silvicultura
    12, 0.001, # Formação Campestre
    15, 0.0288, # Pastagem
    21, 0.2558, # Mosaico de Usos
    24, 0.0075, # Área Urbanizada
    25, 0.0100, # Outras Áreas Não Vegetadas
    30, 0.0000, # Mineração
    33, 0.0000, # Rio, Lago e Oceano
    41, 0.2558, # Outras Lavouras Temporárias
    46, 0.2558, # Café
    48, 0.2558  # Outras Lavouras Perenes
  ), ncol = 2, byrow = TRUE)

  message("Reclassificando as classes de uso para os valores do Fator CP...")
  fator_cp_calculado <- classify(uso_solo, rcl = matriz_reclass_cp, others = NA)

  fator_cp_proj <- terra::project(fator_cp_calculado, target_crs, method = "near")

  e <- ext(aoi)

  width <- e$xmax - e$xmin
  height <- e$ymax - e$ymin

  e_exp <- ext(
    e$xmin - 0.05 * width,
    e$xmax + 0.05 * width,
    e$ymin - 0.05 * height,
    e$ymax + 0.05 * height
  )

  r_template <- rast(e_exp, resolution = c(30, 30), crs = target_crs)

  fator_cp_resampled <- terra::resample(fator_cp_proj, r_template, method = "near")

  fator_cp_final <- terra::mask(fator_cp_resampled, aoi)

  plot(fator_cp_final)
  return(fator_cp_final)
}

#' Função para obtenção da Universal Soil Loss Equation (USLE)
#'
#' @param aoi A área de estudo a ser utilizada para o cálculo da USLE
#' @param R Fator R da USLE
#' @param K Fator K da USLE
#' @param LS Fator LS da USLE
#' @param CP Fator CP da USLE
#'
#' @returns Mapa da Universal Soil Loss Equation (USLE)
#' @export
#'
#' @examples
USLE <- function(aoi, R, K, LS, CP) {

  e <- ext(aoi)
  width <- e$xmax - e$xmin
  height <- e$ymax - e$ymin

  e_exp <- ext(
    e$xmin - 0.05 * width,
    e$xmax + 0.05 * width,
    e$ymin - 0.05 * height,
    e$ymax + 0.05 * height
  )

  r_template <- rast(e_exp, resolution = c(30, 30))

  USLE_raw <- R * K * LS * CP

  # 5. Reamostra para o template
  USLE_resampled <- resample(USLE_raw, r_template, method = "bilinear")

  # 6. Aplica máscara da área
  USLE_masked <- mask(USLE_resampled, aoi)

  # 7. Classificação
  matriz <- matrix(c(
    -1,    15,   1,  # Nula a moderada
    15,   50,   2,  # Média
    50,  120,   3,  # Média a forte
    120, 200,   4,  # Forte
    200, Inf,   5   # Muito forte
  ), ncol = 3, byrow = TRUE)

  USLE_class <- classify(USLE_masked, matriz)

  # 8. Plot e retorno
  plot(USLE_class)
  return(USLE_class)
}
