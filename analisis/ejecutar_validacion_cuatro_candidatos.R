# -----------------------------------------------------------------------------
# ETAPA 6: validacion predictiva de dos SARIMAX, ETS automatico y naive semanal.
# Uso desde la raiz: Rscript analisis/ejecutar_validacion_cuatro_candidatos.R [--forzar]
# -----------------------------------------------------------------------------

args_all <- commandArgs(trailingOnly = FALSE)
archivo_script <- sub("^--file=", "", args_all[grepl("^--file=", args_all)])
if (length(archivo_script) == 1L && nzchar(archivo_script)) {
  raiz <- normalizePath(file.path(dirname(archivo_script), ".."),
                        winslash = "/", mustWork = TRUE)
} else if (file.exists(file.path(getwd(), "README.md")) && dir.exists(file.path(getwd(), "R"))) {
  raiz <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
} else {
  stop("Ejecute el script desde la raiz del repositorio o mediante Rscript.", call. = FALSE)
}

paquetes <- c("readxl", "forecast", "tsoutliers")
faltantes <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltantes)) {
  stop("Faltan paquetes requeridos: ", paste(faltantes, collapse = ", "),
       ". Instálelos antes de continuar.", call. = FALSE)
}

# Cargar funciones del proyecto; no se ejecutan las etapas 0-5 ni se reestiman
# los modelos de muestra completa. Los ajustes se hacen dentro de cada origen.
archivos_R <- sort(list.files(file.path(raiz, "R"), pattern = "\\.R$", full.names = TRUE))
for (f in archivos_R) sys.source(f, envir = .GlobalEnv)
sys.source(file.path(raiz, "analisis", "funciones_validacion_cuatro_candidatos.R"),
           envir = .GlobalEnv)

archivo_datos <- file.path(raiz, "datos", "incidentes_viales_motos.xlsx")
archivo_base <- file.path(raiz, "salidas", "fase_etapas_0_3.rds")
archivo_refinamiento <- file.path(raiz, "salidas", "refinamiento_sarimax",
                                  "refinamiento_sarimax.rds")
archivo_resumen_ref <- file.path(raiz, "salidas", "refinamiento_sarimax",
                                 "resumen_refinamiento_sarimax.csv")
archivo_resultados_atipicos <- file.path(raiz, "salidas",
  "identificacion_atipicos_sarimax_d1", "resumen_ejecucion.csv")

requeridos <- c(archivo_datos, archivo_base, archivo_refinamiento,
                archivo_resumen_ref, archivo_resultados_atipicos)
if (!all(file.exists(requeridos))) {
  stop("Faltan datos, cachés o resultados de la etapa SARIMAX/atípicos. No se inicia la validación.",
       call. = FALSE)
}

base_cache <- readRDS(archivo_base)
refinamiento <- readRDS(archivo_refinamiento)
if (!identical(refinamiento$estado, "refinamiento_completado")) {
  stop("El refinamiento SARIMAX no está marcado como completado.", call. = FALSE)
}

# Reconstruir el conteo diario desde el archivo original y comprobar que coincide
# con la cache que alimentó las etapas 0-5.
datos <- leer_serie(archivo_datos, frecuencia = 7L)
fechas <- as.Date(datos$fechas)
conteos <- as.numeric(datos$conteos)
if (is.null(base_cache$datos$fechas) || !identical(fechas, as.Date(base_cache$datos$fechas))) {
  stop("Las fechas reconstruidas no coinciden con la cache de etapas 0-3.", call. = FALSE)
}
if (!is.null(base_cache$datos$conteos) &&
    !isTRUE(all.equal(conteos, as.numeric(base_cache$datos$conteos), tolerance = 0))) {
  stop("Los conteos reconstruidos no coinciden con la cache de etapas 0-3.", call. = FALSE)
}
if (length(conteos) != 2435L || min(fechas) != as.Date("2015-01-01") ||
    max(fechas) != as.Date("2021-08-31")) {
  stop("La muestra no coincide con el periodo documentado (2015-01-01 a 2021-08-31; 2435 dias).",
       call. = FALSE)
}
if (any(!is.finite(conteos)) || any(conteos <= 0)) {
  stop("Box-Cox requiere conteos diarios estrictamente positivos.", call. = FALSE)
}

# Configuracion explicita y versionada de la validacion predictiva.
archivo_config_validacion <- file.path(raiz, "config", "decisiones_validacion_sarimax.R")
if (!file.exists(archivo_config_validacion)) {
  stop("Falta config/decisiones_validacion_sarimax.R.", call. = FALSE)
}
config_validacion_env <- new.env(parent = .GlobalEnv)
sys.source(archivo_config_validacion, envir = config_validacion_env)
if (!exists("decisiones_validacion_sarimax", envir = config_validacion_env) ||
    !is.list(config_validacion_env$decisiones_validacion_sarimax)) {
  stop("La configuracion de validacion no contiene decisiones_validacion_sarimax.", call. = FALSE)
}
decisiones_validacion <- config_validacion_env$decisiones_validacion_sarimax

# El numero de workers es una decision de ejecucion, no del protocolo estadistico.
# Los lanzadores oficiales pueden sobrescribirlo mediante esta opcion de R.
n_workers_config <- as.integer(decisiones_validacion$n_workers)
n_workers_opcion <- getOption("validacion_sarimax.n_workers", NULL)
if (!is.null(n_workers_opcion)) {
  n_workers_config <- as.integer(n_workers_opcion)
}
if (length(n_workers_config) != 1L || is.na(n_workers_config) || n_workers_config < 1L) {
  stop("El numero de workers debe ser un entero positivo.", call. = FALSE)
}

# Cargar el protocolo Box-Cox, los modelos y los regresores.
periodo <- as.integer(decisiones_validacion$periodo)
boxcox_perfil <- decisiones_validacion$boxcox_perfil
if (!is.list(boxcox_perfil)) {
  stop("La configuracion debe definir boxcox_perfil para estimar lambda por origen.")
}
boxcox_p_aux <- as.integer(boxcox_perfil$p_aux)
boxcox_p_sens <- as.integer(boxcox_perfil$p_sens)
boxcox_lambda_limites <- as.numeric(boxcox_perfil$lambda_limites)
boxcox_paso_lambda <- as.numeric(boxcox_perfil$paso_lambda)
fecha_intervencion <- as.Date(decisiones_validacion$fecha_intervencion)
exogenas <- as.character(decisiones_validacion$exogenas)
modelos_sarimax <- especificaciones_sarimax_validacion()
modelos_sarimax_config <- as.character(decisiones_validacion$modelos_sarimax)
modelos_sarimax_codigo <- vapply(modelos_sarimax, function(x) x$modelo, character(1))
modelos_referencia_esperados <- c("ETS", "Ingenuo estacional")
modelos_referencia <- as.character(decisiones_validacion$modelos_referencia)
if (length(exogenas) != 11L || anyNA(exogenas) || any(!nzchar(exogenas)) ||
    anyDuplicated(exogenas) || !identical(modelos_sarimax_config, modelos_sarimax_codigo) ||
    !identical(modelos_referencia, modelos_referencia_esperados)) {
  stop("La lista de candidatos o los once regresores no coincide con la configuracion acordada.",
       call. = FALSE)
}
if (is.null(base_cache$xreg_calendario)) {
  stop("La cache de etapas 0-3 no contiene la matriz de calendario.", call. = FALSE)
}
xreg_completo <- as.matrix(base_cache$xreg_calendario)
if (nrow(xreg_completo) != length(conteos) ||
    !all(exogenas %in% colnames(xreg_completo))) {
  stop("La matriz de calendario no contiene los once regresores finales o no está alineada.",
       call. = FALSE)
}
xreg_calendario <- xreg_completo[, exogenas, drop = FALSE]
storage.mode(xreg_calendario) <- "double"
if (any(!is.finite(xreg_calendario))) stop("Hay regresores de calendario no finitos.")

# Confirmar que la tabla de refinamiento contiene exactamente los dos candidatos
# con d=1, D=0 y las once exógenas acordadas.
resumen_ref <- utils::read.csv(archivo_resumen_ref, stringsAsFactors = FALSE,
                               check.names = FALSE, fileEncoding = "UTF-8")
for (spec in modelos_sarimax) {
  fila <- resumen_ref[resumen_ref$modelo == spec$modelo, , drop = FALSE]
  if (nrow(fila) != 1L || fila$d[1] != 1L || fila$D[1] != 0L ||
      fila$n_exogenas_finales[1] != length(exogenas)) {
    stop("El refinamiento no confirma la especificación y los once regresores de ", spec$modelo, ".")
  }
  nombres_ref <- trimws(strsplit(fila$exogenas_finales[1], ";", fixed = TRUE)[[1]])
  if (!setequal(nombres_ref, exogenas)) {
    stop("Los regresores del refinamiento no coinciden con la configuración vigente de ", spec$modelo, ".")
  }
}

# Verificar que la última detección de atípicos terminó para los dos co-finalistas.
resumen_atipicos <- utils::read.csv(archivo_resultados_atipicos,
                                    stringsAsFactors = FALSE, check.names = FALSE)
if (nrow(resumen_atipicos) != 2L || any(resumen_atipicos$estado != "OK")) {
  stop("La identificación de atípicos no contiene dos ejecuciones OK. Revise etapa 5 antes de validar.")
}

# Parámetros del detector ya fijados en el proyecto; ejecutar_tso del flujo antiguo
# permanece FALSE. Aquí se aplica Chen-Liu dentro de cada entrenamiento, sin fuga.
config_analisis_env <- new.env(parent = .GlobalEnv)
sys.source(file.path(raiz, "config", "decisiones_analisis.R"), envir = config_analisis_env)
if (!exists("decisiones_analisis", envir = config_analisis_env) ||
    !is.list(config_analisis_env$decisiones_analisis)) {
  stop("No se pudo cargar config/decisiones_analisis.R.")
}
decisiones_analisis_validacion <- config_analisis_env$decisiones_analisis
umbral_atipicos <- as.numeric(decisiones_analisis_validacion$umbral_atipicos)
delta_TC <- as.numeric(decisiones_analisis_validacion$delta_TC)
maxit_atipicos <- as.integer(decisiones_analisis_validacion$maxit_atipicos)
maxit_iloop <- as.integer(decisiones_analisis_validacion$maxit_iloop)
maxit_oloop <- as.integer(decisiones_analisis_validacion$maxit_oloop)
if (maxit_atipicos != 1L || !is.finite(umbral_atipicos) ||
    !is.finite(delta_TC) || maxit_iloop < 1L || maxit_oloop < 1L) {
  stop("Los parámetros Chen-Liu no coinciden con la configuración documentada.")
}

horizonte <- as.integer(decisiones_validacion$horizonte)
origenes_por_bloque <- as.integer(decisiones_validacion$origenes_por_bloque)
minimo_entrenamiento <- as.integer(decisiones_validacion$minimo_entrenamiento)
ventana_deslizante <- as.integer(decisiones_validacion$ventana_deslizante)
n_workers <- n_workers_config
fecha_inicio_bloque_pre <- as.Date(decisiones_validacion$fecha_inicio_bloque_pre)
if (anyNA(c(periodo, fecha_intervencion, horizonte,
            origenes_por_bloque, minimo_entrenamiento, ventana_deslizante,
            n_workers, fecha_inicio_bloque_pre, boxcox_p_aux, boxcox_p_sens,
            boxcox_lambda_limites, boxcox_paso_lambda)) ||
    length(boxcox_lambda_limites) != 2L ||
    boxcox_lambda_limites[1] >= boxcox_lambda_limites[2] ||
    boxcox_paso_lambda <= 0 || boxcox_p_aux < 1L || boxcox_p_sens < 1L ||
    periodo != 7L || horizonte < 1L ||
    origenes_por_bloque != 25L || minimo_entrenamiento < 730L ||
    ventana_deslizante < minimo_entrenamiento || n_workers < 1L) {
  stop("La configuracion de validacion contiene parametros no admitidos por el protocolo.",
       call. = FALSE)
}
origenes <- crear_origenes_validacion_cuatro(
  fechas, fecha_intervencion, horizonte, origenes_por_bloque,
  minimo_entrenamiento, fecha_inicio_pre = fecha_inicio_bloque_pre
)

configuracion <- list(
  boxcox = "Perfil Box-Cox estimado exclusivamente con el entrenamiento de cada origen",
  boxcox_p_aux = boxcox_p_aux,
  boxcox_p_sens = boxcox_p_sens,
  boxcox_lambda_limites = boxcox_lambda_limites,
  boxcox_paso_lambda = boxcox_paso_lambda,
  periodo = periodo,
  fecha_inicio_bloque_prepandemia = as.character(fecha_inicio_bloque_pre),
  fecha_intervencion_LS = as.character(fecha_intervencion),
  intervencion_conocida_solo_despues_de_observarla = TRUE,
  modelos = vapply(modelos_sarimax, function(x) x$modelo, character(1)),
  referentes = modelos_referencia,
  exogenas = exogenas,
  horizonte = horizonte,
  origenes_por_bloque = origenes_por_bloque,
  minimo_entrenamiento = minimo_entrenamiento,
  ventanas = c("expansiva", "deslizante"),
  ventana_deslizante = ventana_deslizante,
  TSO_por_origen = TRUE,
  umbral_atipicos = umbral_atipicos,
  delta_TC = delta_TC,
  maxit_atipicos = maxit_atipicos,
  maxit_iloop = maxit_iloop,
  maxit_oloop = maxit_oloop,
  evaluacion_en_conteos_originales = TRUE
)

archivos_firma <- c(
  archivo_datos, archivo_base, archivo_refinamiento, archivo_resumen_ref,
  archivo_resultados_atipicos,
  archivos_R,
  file.path(raiz, "analisis", "funciones_validacion_cuatro_candidatos.R"),
  file.path(raiz, "analisis", "ejecutar_validacion_cuatro_candidatos.R"),
  file.path(raiz, "config", "decisiones_analisis.R"),
  archivo_config_validacion
)
firma <- crear_firma_validacion_cuatro(archivos_firma, configuracion)

carpeta_salida <- file.path(raiz, "salidas", "validacion_cuatro_candidatos_sarimax")
carpeta_figuras <- file.path(raiz, "figs", "validacion_cuatro_candidatos_sarimax")
archivo_firma_salida <- file.path(carpeta_salida, "firma_validacion.rds")
firma_anterior <- NULL
if (dir.exists(carpeta_salida)) {
  firma_anterior <- if (file.exists(archivo_firma_salida)) {
    tryCatch(readRDS(archivo_firma_salida), error = function(e) NULL)
  } else NULL
  if (is.null(firma_anterior) || !identical(firma_anterior$firma_id, firma$id)) {
    carpeta_historico <- file.path(raiz, "salidas", "historico_validacion")
    dir.create(carpeta_historico, recursive = TRUE, showWarnings = FALSE)
    destino_historico <- file.path(
      carpeta_historico,
      paste0("validacion_cuatro_candidatos_sarimax_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    )
    if (!file.rename(carpeta_salida, destino_historico)) {
      stop("No se pudo archivar la salida previa de validacion; se detiene para no mezclar firmas.",
           call. = FALSE)
    }
  } else {
    # Los resultados se regeneran desde los checkpoints. Se eliminan tablas
    # previas para que un fallo a mitad de esta ejecución no deje métricas
    # antiguas con apariencia de pertenecer al intento actual.
    archivos_previos <- list.files(carpeta_salida, full.names = TRUE,
                                   all.files = TRUE, no.. = TRUE)
    if (length(archivos_previos)) unlink(archivos_previos, recursive = TRUE, force = TRUE)
  }
}
firma_coincide <- !is.null(firma_anterior) && identical(firma_anterior$firma_id, firma$id)
if (dir.exists(carpeta_figuras)) {
  if (!firma_coincide) {
    carpeta_historico_figuras <- file.path(raiz, "figs", "historico_validacion")
    dir.create(carpeta_historico_figuras, recursive = TRUE, showWarnings = FALSE)
    destino_figuras <- file.path(
      carpeta_historico_figuras,
      paste0("validacion_cuatro_candidatos_sarimax_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    )
    if (!file.rename(carpeta_figuras, destino_figuras)) {
      stop("No se pudieron archivar las figuras de una firma anterior; no se mezclarán gráficos.",
           call. = FALSE)
    }
  } else {
    figuras_previas <- list.files(carpeta_figuras, full.names = TRUE,
                                  all.files = TRUE, no.. = TRUE)
    if (length(figuras_previas)) unlink(figuras_previas, recursive = TRUE, force = TRUE)
  }
}
dir.create(carpeta_salida, recursive = TRUE, showWarnings = FALSE)
dir.create(carpeta_figuras, recursive = TRUE, showWarnings = FALSE)
saveRDS(list(firma_id = firma$id, firma = firma$firma,
             estado = "en_ejecucion", fecha_inicio = Sys.time()),
        archivo_firma_salida, version = 3)
carpeta_checkpoint <- file.path(raiz, "salidas", "validacion_checkpoint_cuatro_candidatos", firma$id)
forzar <- "--forzar" %in% commandArgs(trailingOnly = TRUE)
if (forzar && dir.exists(carpeta_checkpoint)) {
  unlink(carpeta_checkpoint, recursive = TRUE, force = TRUE)
}
dir.create(carpeta_checkpoint, recursive = TRUE, showWarnings = FALSE)

# Exportar la definición del protocolo y las fechas antes de comenzar los ajustes.
escribir_tabla_cuatro(origenes, file.path(carpeta_salida, "origenes_validacion.csv"))
protocolo <- data.frame(
  parametro = names(configuracion),
  valor = vapply(configuracion, function(x) paste(as.character(x), collapse = "; "), character(1)),
  stringsAsFactors = FALSE
)
escribir_tabla_cuatro(protocolo, file.path(carpeta_salida, "protocolo_validacion.csv"))

conteos_modelo <- list()
eventos_modelo <- list()
for (ventana in c("expansiva", "deslizante")) {
  message("\n============================================================")
  message("VALIDACION DE CUATRO CANDIDATOS: ventana ", ventana)
  message("============================================================")
  ctx <- list(
    conteos = conteos, fechas = fechas, xreg_calendario = xreg_calendario,
    origenes = origenes, horizonte = horizonte, ventana = ventana,
    longitud_ventana = ventana_deslizante, minimo_entrenamiento = minimo_entrenamiento,
    modelos_sarimax = modelos_sarimax, fecha_intervencion = fecha_intervencion,
    periodo = periodo,
    boxcox_p_aux = boxcox_p_aux, boxcox_p_sens = boxcox_p_sens,
    boxcox_lambda_limites = boxcox_lambda_limites,
    boxcox_paso_lambda = boxcox_paso_lambda,
    umbral_atipicos = umbral_atipicos, delta_TC = delta_TC,
    maxit_atipicos = maxit_atipicos, maxit_iloop = maxit_iloop,
    maxit_oloop = maxit_oloop
  )
  t0 <- Sys.time()
  resultado_ventana <- backtest_ventana_cuatro(
    ctx = ctx,
    checkpoint_dir = file.path(carpeta_checkpoint, ventana),
    firma = firma$firma,
    n_workers = n_workers
  )
  conteos_modelo[[ventana]] <- resultado_ventana$pronosticos
  eventos_modelo[[ventana]] <- resultado_ventana$eventos_entrenamiento
  message("Ventana ", ventana, " finalizada en ",
          round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), " minutos.")
}

pronosticos_expansiva <- conteos_modelo$expansiva
pronosticos_deslizante <- conteos_modelo$deslizante
eventos_expansiva <- eventos_modelo$expansiva
eventos_deslizante <- eventos_modelo$deslizante

# Tabla compacta para auditar el lambda estimado en cada origen y ventana.
columnas_lambda <- c("id_origen", "bloque", "fecha_origen", "ventana", "lambda")
lambda_por_origen <- unique(rbind(
  pronosticos_expansiva[, columnas_lambda, drop = FALSE],
  pronosticos_deslizante[, columnas_lambda, drop = FALSE]
))
lambda_por_origen <- lambda_por_origen[order(lambda_por_origen$ventana,
                                               lambda_por_origen$id_origen), , drop = FALSE]
escribir_tabla_cuatro(lambda_por_origen,
  file.path(carpeta_salida, "lambda_por_origen.csv"))

resumen_fallos_ventana <- function(pronosticos, nombre_ventana) {
  do.call(rbind, lapply(split(pronosticos, pronosticos$modelo), function(z) {
    origenes_fallidos <- unique(z$id_origen[z$estado_modelo != "OK"])
    origenes_tso_fallidos <- unique(z$id_origen[grepl("TSO ERROR", z$estado_tso, fixed = TRUE)])
    data.frame(
      ventana = nombre_ventana,
      modelo = z$modelo[1],
      n_pronosticos = nrow(z),
      n_pronosticos_validos = sum(z$estado_modelo == "OK" & is.finite(z$pronostico)),
      n_origenes_fallidos = length(origenes_fallidos),
      n_origenes_TSO_fallidos = length(origenes_tso_fallidos),
      stringsAsFactors = FALSE
    )
  }))
}

resumen_fallos <- rbind(
  resumen_fallos_ventana(pronosticos_expansiva, "expansiva"),
  resumen_fallos_ventana(pronosticos_deslizante, "deslizante")
)
comunes_expansiva <- filtrar_pronosticos_comunes_cuatro(pronosticos_expansiva)
comunes_deslizante <- filtrar_pronosticos_comunes_cuatro(pronosticos_deslizante)
claves_comunes <- function(x) {
  if (!nrow(x)) return(0L)
  nrow(unique(x[, c("ventana", "id_origen", "bloque", "fecha_origen",
                    "fecha_objetivo", "horizonte"), drop = FALSE]))
}
resumen_muestras_comunes <- data.frame(
  ventana = c("expansiva", "deslizante"),
  origenes_programados = nrow(origenes),
  origenes_comunes = c(length(unique(comunes_expansiva$id_origen)),
                       length(unique(comunes_deslizante$id_origen))),
  pronosticos_comunes = c(claves_comunes(comunes_expansiva),
                          claves_comunes(comunes_deslizante)),
  pronosticos_posibles = rep(nrow(origenes) * horizonte, 2L),
  registros_comunes_cuatro_modelos = c(nrow(comunes_expansiva),
                                       nrow(comunes_deslizante)),
  registros_posibles_cuatro_modelos = rep(4L * nrow(origenes) * horizonte, 2L),
  stringsAsFactors = FALSE
)
if (!nrow(comunes_expansiva) || !nrow(comunes_deslizante)) {
  escribir_tabla_cuatro(pronosticos_expansiva,
    file.path(carpeta_salida, "pronosticos_expansiva.csv"))
  escribir_tabla_cuatro(pronosticos_deslizante,
    file.path(carpeta_salida, "pronosticos_deslizante.csv"))
  escribir_tabla_cuatro(resumen_fallos,
    file.path(carpeta_salida, "resumen_fallos_modelos_tso.csv"))
  escribir_tabla_cuatro(resumen_muestras_comunes,
    file.path(carpeta_salida, "muestras_comunes.csv"))
  stop("No hay pronosticos comunes exitosos para comparar los cuatro modelos. Revise resumen_fallos_modelos_tso.csv.",
       call. = FALSE)
}

metricas_horizonte <- resumir_metricas_cuatro(pronosticos_expansiva, por_bloque = FALSE)
metricas_bloque <- resumir_metricas_cuatro(pronosticos_expansiva, por_bloque = TRUE)
cobertura_horizonte <- resumir_cobertura_cuatro(pronosticos_expansiva, por_bloque = FALSE)
cobertura_bloque <- resumir_cobertura_cuatro(pronosticos_expansiva, por_bloque = TRUE)
metricas_globales <- resumir_global_cuatro(pronosticos_expansiva)
dm_hln <- comparar_dm_cuatro(pronosticos_expansiva)

# Sensibilidad: excluir el bloque de origenes alrededor de la transicion de 2020.
# Los dos bloques restantes se mantienen separados al calcular DM-HLN.
pronosticos_sin_bloque_2020 <- pronosticos_expansiva[
  pronosticos_expansiva$bloque != "Transicion de restricciones 2020", , drop = FALSE
]
metricas_sin_bloque_2020 <- resumir_metricas_cuatro(pronosticos_sin_bloque_2020, FALSE)
metricas_sin_bloque_2020_por_bloque <- resumir_metricas_cuatro(pronosticos_sin_bloque_2020, TRUE)
dm_sin_bloque_2020 <- comparar_dm_cuatro(pronosticos_sin_bloque_2020)

metricas_deslizante <- resumir_metricas_cuatro(pronosticos_deslizante, FALSE)
metricas_deslizante_por_bloque <- resumir_metricas_cuatro(pronosticos_deslizante, TRUE)
metricas_globales_deslizante <- resumir_global_cuatro(pronosticos_deslizante)
cobertura_deslizante <- resumir_cobertura_cuatro(pronosticos_deslizante, FALSE)
cobertura_deslizante_por_bloque <- resumir_cobertura_cuatro(pronosticos_deslizante, TRUE)
dm_deslizante <- comparar_dm_cuatro(pronosticos_deslizante)

# Sensibilidad al excluir el bloque de transición de 2020 en ambas ventanas.
pronosticos_sin_bloque_2020_deslizante <- pronosticos_deslizante[
  pronosticos_deslizante$bloque != "Transicion de restricciones 2020", , drop = FALSE
]
metricas_sin_bloque_2020_deslizante <- resumir_metricas_cuatro(
  pronosticos_sin_bloque_2020_deslizante, FALSE
)
metricas_sin_bloque_2020_por_bloque_deslizante <- resumir_metricas_cuatro(
  pronosticos_sin_bloque_2020_deslizante, TRUE
)
dm_sin_bloque_2020_deslizante <- comparar_dm_cuatro(
  pronosticos_sin_bloque_2020_deslizante
)

metricas_sin_bloque_2020_ambas_ventanas <- rbind(
  metricas_sin_bloque_2020,
  metricas_sin_bloque_2020_deslizante
)
metricas_sin_bloque_2020_por_bloque_ambas_ventanas <- rbind(
  metricas_sin_bloque_2020_por_bloque,
  metricas_sin_bloque_2020_por_bloque_deslizante
)
metricas_globales_sin_bloque_2020 <- rbind(
  resumir_global_cuatro(pronosticos_sin_bloque_2020),
  resumir_global_cuatro(pronosticos_sin_bloque_2020_deslizante)
)
dm_sin_bloque_2020_ambas_ventanas <- rbind(
  dm_sin_bloque_2020,
  dm_sin_bloque_2020_deslizante
)

comparacion_ventanas <- merge(
  metricas_horizonte[, c("modelo", "horizonte", "n_pronosticos", "MASE", "RMSE", "MAE")],
  metricas_deslizante[, c("modelo", "horizonte", "n_pronosticos", "MASE", "RMSE", "MAE")],
  by = c("modelo", "horizonte"), suffixes = c("_expansiva", "_deslizante")
)
comparacion_ventanas$diferencia_MASE_pct <- 100 *
  (comparacion_ventanas$MASE_deslizante - comparacion_ventanas$MASE_expansiva) /
  comparacion_ventanas$MASE_expansiva
comparacion_ventanas$cobertura80_expansiva <- cobertura_horizonte$cobertura80[
  match(paste(comparacion_ventanas$modelo, comparacion_ventanas$horizonte),
        paste(cobertura_horizonte$modelo, cobertura_horizonte$horizonte))]
comparacion_ventanas$cobertura80_deslizante <- cobertura_deslizante$cobertura80[
  match(paste(comparacion_ventanas$modelo, comparacion_ventanas$horizonte),
        paste(cobertura_deslizante$modelo, cobertura_deslizante$horizonte))]
comparacion_ventanas$cobertura95_expansiva <- cobertura_horizonte$cobertura95[
  match(paste(comparacion_ventanas$modelo, comparacion_ventanas$horizonte),
        paste(cobertura_horizonte$modelo, cobertura_horizonte$horizonte))]
comparacion_ventanas$cobertura95_deslizante <- cobertura_deslizante$cobertura95[
  match(paste(comparacion_ventanas$modelo, comparacion_ventanas$horizonte),
        paste(cobertura_deslizante$modelo, cobertura_deslizante$horizonte))]

# Tablas y objetos reproducibles; no se toca la cache de etapas 0-5.
escribir_tabla_cuatro(pronosticos_expansiva, file.path(carpeta_salida, "pronosticos_expansiva.csv"))
escribir_tabla_cuatro(pronosticos_deslizante, file.path(carpeta_salida, "pronosticos_deslizante.csv"))
escribir_tabla_cuatro(metricas_horizonte, file.path(carpeta_salida, "metricas_horizonte_expansiva.csv"))
escribir_tabla_cuatro(metricas_bloque, file.path(carpeta_salida, "metricas_por_bloque_expansiva.csv"))
escribir_tabla_cuatro(cobertura_horizonte, file.path(carpeta_salida, "cobertura_horizonte_expansiva.csv"))
escribir_tabla_cuatro(cobertura_bloque, file.path(carpeta_salida, "cobertura_por_bloque_expansiva.csv"))
escribir_tabla_cuatro(metricas_globales, file.path(carpeta_salida, "metricas_globales_expansiva.csv"))
escribir_tabla_cuatro(dm_hln, file.path(carpeta_salida, "diebold_mariano_hln_expansiva.csv"))
escribir_tabla_cuatro(metricas_sin_bloque_2020, file.path(carpeta_salida, "metricas_sin_bloque_2020.csv"))
escribir_tabla_cuatro(metricas_sin_bloque_2020_por_bloque, file.path(carpeta_salida, "metricas_sin_bloque_2020_por_bloque.csv"))
escribir_tabla_cuatro(dm_sin_bloque_2020, file.path(carpeta_salida, "diebold_mariano_hln_sin_bloque_2020.csv"))
escribir_tabla_cuatro(dm_sin_bloque_2020, file.path(carpeta_salida, "diebold_mariano_hln_sin_bloque_2020_expansiva.csv"))
escribir_tabla_cuatro(metricas_sin_bloque_2020_ambas_ventanas,
  file.path(carpeta_salida, "metricas_sin_bloque_2020_ambas_ventanas.csv"))
escribir_tabla_cuatro(metricas_sin_bloque_2020_por_bloque_ambas_ventanas,
  file.path(carpeta_salida, "metricas_sin_bloque_2020_por_bloque_ambas_ventanas.csv"))
escribir_tabla_cuatro(metricas_globales_sin_bloque_2020,
  file.path(carpeta_salida, "metricas_globales_sin_bloque_2020.csv"))
escribir_tabla_cuatro(dm_sin_bloque_2020_deslizante,
  file.path(carpeta_salida, "diebold_mariano_hln_sin_bloque_2020_deslizante.csv"))
escribir_tabla_cuatro(dm_sin_bloque_2020_ambas_ventanas,
  file.path(carpeta_salida, "diebold_mariano_hln_sin_bloque_2020_ambas_ventanas.csv"))
escribir_tabla_cuatro(metricas_deslizante, file.path(carpeta_salida, "metricas_horizonte_deslizante.csv"))
escribir_tabla_cuatro(metricas_deslizante_por_bloque, file.path(carpeta_salida, "metricas_por_bloque_deslizante.csv"))
escribir_tabla_cuatro(metricas_globales_deslizante, file.path(carpeta_salida, "metricas_globales_deslizante.csv"))
escribir_tabla_cuatro(cobertura_deslizante, file.path(carpeta_salida, "cobertura_horizonte_deslizante.csv"))
escribir_tabla_cuatro(cobertura_deslizante_por_bloque, file.path(carpeta_salida, "cobertura_por_bloque_deslizante.csv"))
escribir_tabla_cuatro(dm_deslizante, file.path(carpeta_salida, "diebold_mariano_hln_deslizante.csv"))
escribir_tabla_cuatro(comparacion_ventanas, file.path(carpeta_salida, "sensibilidad_ventanas.csv"))
escribir_tabla_cuatro(resumen_fallos, file.path(carpeta_salida, "resumen_fallos_modelos_tso.csv"))
escribir_tabla_cuatro(resumen_muestras_comunes, file.path(carpeta_salida, "muestras_comunes.csv"))
if (is.data.frame(eventos_expansiva) && nrow(eventos_expansiva)) {
  escribir_tabla_cuatro(eventos_expansiva, file.path(carpeta_salida, "atipicos_detectados_por_origen_expansiva.csv"))
}
if (is.data.frame(eventos_deslizante) && nrow(eventos_deslizante)) {
  escribir_tabla_cuatro(eventos_deslizante, file.path(carpeta_salida, "atipicos_detectados_por_origen_deslizante.csv"))
}

configuracion_ejecucion <- data.frame(
  elemento = c("Estado", "Firma", "Numero de origenes", "Horizonte", "Ventanas",
               "Modelo de referencia", "Estimacion Box-Cox", "Fecha LS conocida",
               "Regresores de calendario", "Deteccion Chen-Liu por origen",
               "Prediccion evaluada en", "Workers usados (solo ejecucion)"),
  valor = c(if (any(resumen_fallos$n_origenes_fallidos > 0L)) "Completada con origenes excluidos por fallos" else "Completada sin fallos", firma$id, nrow(origenes), horizonte, "Expansiva y deslizante (730 días)",
            "ETS automatico y naive estacional",
            "Lambda estimado por origen con su entrenamiento", as.character(fecha_intervencion),
            paste(exogenas, collapse = "; "), "Si; exclusivamente con el entrenamiento de cada origen",
            "Conteos diarios originales", n_workers),
  stringsAsFactors = FALSE
)
escribir_tabla_cuatro(configuracion_ejecucion, file.path(carpeta_salida, "resumen_ejecucion.csv"))

resultado_validacion <- list(
  origenes = origenes,
  pronosticos_expansiva = pronosticos_expansiva,
  pronosticos_deslizante = pronosticos_deslizante,
  metricas_horizonte = metricas_horizonte,
  metricas_por_bloque = metricas_bloque,
  cobertura_horizonte = cobertura_horizonte,
  cobertura_por_bloque = cobertura_bloque,
  metricas_globales = metricas_globales,
  dm_hln = dm_hln,
  metricas_sin_bloque_2020 = metricas_sin_bloque_2020,
  metricas_sin_bloque_2020_deslizante = metricas_sin_bloque_2020_deslizante,
  metricas_sin_bloque_2020_ambas_ventanas = metricas_sin_bloque_2020_ambas_ventanas,
  metricas_sin_bloque_2020_por_bloque_ambas_ventanas = metricas_sin_bloque_2020_por_bloque_ambas_ventanas,
  metricas_globales_sin_bloque_2020 = metricas_globales_sin_bloque_2020,
  dm_sin_bloque_2020 = dm_sin_bloque_2020,
  dm_sin_bloque_2020_deslizante = dm_sin_bloque_2020_deslizante,
  dm_sin_bloque_2020_ambas_ventanas = dm_sin_bloque_2020_ambas_ventanas,
  metricas_deslizante = metricas_deslizante,
  metricas_deslizante_por_bloque = metricas_deslizante_por_bloque,
  metricas_globales_deslizante = metricas_globales_deslizante,
  cobertura_deslizante = cobertura_deslizante,
  cobertura_deslizante_por_bloque = cobertura_deslizante_por_bloque,
  dm_deslizante = dm_deslizante,
  sensibilidad_ventanas = comparacion_ventanas,
  eventos_entrenamiento_expansiva = eventos_expansiva,
  eventos_entrenamiento_deslizante = eventos_deslizante,
  resumen_fallos = resumen_fallos,
  muestras_comunes = resumen_muestras_comunes,
  configuracion = configuracion,
  firma = firma$firma,
  firma_id = firma$id
)
saveRDS(resultado_validacion, file.path(carpeta_salida, "resultado_validacion.rds"), version = 3)
crear_graficos_validacion_cuatro(metricas_horizonte, cobertura_horizonte,
                                 carpeta_figuras, ventana = "expansiva")
crear_graficos_validacion_cuatro(metricas_deslizante, cobertura_deslizante,
                                 carpeta_figuras, ventana = "deslizante")
saveRDS(list(firma_id = firma$id, firma = firma$firma,
             estado = "completada", fecha_inicio = readRDS(archivo_firma_salida)$fecha_inicio,
             fecha_fin = Sys.time()), archivo_firma_salida, version = 3)

cat("\n============================================================\n")
cat("VALIDACION PREDICTIVA DE CUATRO CANDIDATOS COMPLETADA\n")
cat("============================================================\n")
cat("Orígenes:", nrow(origenes), " | Horizonte:", horizonte, "días\n")
cat("Modelos: dos SARIMAX + ETS + ingenuo estacional\n")
cat("Resultados:", carpeta_salida, "\n")
cat("Figuras:", carpeta_figuras, "\n")
cat("Nota: revisar la tabla resumen_fallos_modelos_tso.csv antes de interpretar las métricas.\n")
