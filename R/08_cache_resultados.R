# -----------------------------------------------------------------------------
# 08_cache_resultados.R
# Cache por etapas para recuperar datos, transformacion, EACF e identificacion.
# No reutiliza decisiones de modelo guardadas en ejecuciones anteriores.
# -----------------------------------------------------------------------------

#' Ejecutar o reanudar las etapas 0-3 del analisis
#'
#' Genera la fase de seleccion pendiente. La eleccion interactiva del unico
#' SARIMA se realiza en analisis/revisar_modelos.R y se guarda por separado.
#'
#' @param archivo Ruta al archivo original.
#' @param fecha_corte Fecha maxima incluida o NULL.
#' @param fecha_intervencion Fecha de referencia de la intervencion LS documentada para 2020-03-21.
#' @param frecuencia Periodo de la serie.
#' @param decisiones Lista de decisiones manuales.
#' @param carpeta_cache Carpeta destino de la cache.
#' @param forzar Si TRUE, recalcula la fase intermedia.
#' @return Objeto intermedio en estado seleccion_pendiente.
ejecutar_analisis <- function(archivo,
                              fecha_corte = NULL,
                              fecha_intervencion = as.Date("2020-03-21"),
                              frecuencia = 7,
                              decisiones = list(),
                              carpeta_cache = NULL,
                              forzar = FALSE) {
  if (!file.exists(archivo)) {
    stop("No se encontro el archivo de datos: ", archivo, call. = FALSE)
  }
  decisiones <- normalizar_decisiones(decisiones)
  archivo_abs <- normalizePath(archivo, winslash = "/", mustWork = TRUE)
  raiz_proyecto <- dirname(dirname(archivo_abs))
  carpeta_R <- file.path(raiz_proyecto, "R")
  archivos_R <- sort(list.files(carpeta_R, pattern = "\\.R$", full.names = TRUE))
  if (!length(archivos_R)) {
    stop("No se encontraron funciones .R para construir la firma de cache.", call. = FALSE)
  }
  if (is.null(carpeta_cache)) carpeta_cache <- file.path(raiz_proyecto, "salidas")
  if (!dir.exists(carpeta_cache)) dir.create(carpeta_cache, recursive = TRUE, showWarnings = FALSE)

  hashes <- unname(tools::md5sum(c(archivo_abs, archivos_R)))
  if (anyNA(hashes)) stop("No fue posible calcular la firma MD5.", call. = FALSE)
  paquetes_firma <- c("forecast", "readxl", "urca", "TSA", "uroot", "tsoutliers")
  versiones_paquetes <- vapply(paquetes_firma, function(pkg) {
    if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else "no instalado"
  }, character(1))

  decisiones_fase <- decisiones
  decisiones_fase$modelo_final <- NULL
  firma_fase <- list(
    version_cache = 20L,
    md5_datos = hashes[1L],
    md5_scripts = stats::setNames(hashes[-1L], basename(archivos_R)),
    fecha_corte = if (is.null(fecha_corte)) NA_character_ else as.character(as.Date(fecha_corte)),
    fecha_intervencion = as.character(as.Date(fecha_intervencion)),
    frecuencia = as.integer(frecuencia),
    decisiones = decisiones_fase,
    protocolo = list(
      d = 0L, D = c(0L, 1L),
      identificacion = paste0(
        "EACF; ventana 4x6; primero maximo una X triangular; si no hay vertices, ",
        "respaldo por minimo X triangular, hasta dos pares con desempate por p+q,p,q; ",
        "D0 sobre residuos de seis indicadores ",
        "semanales; D1 sobre primera diferencia estacional"
      ),
      candidatos_estacionales = paste0(
        "rejilla P/Q restringida por ACF de Bartlett y PACF en s, 2s, 3s y 4s ",
        "sobre la serie transformada de cada rama antes de retirar la media semanal"
      ),
      seleccion = "un unico SARIMA aprobado interactivamente por tandas; BIC/AIC dentro de cada D",
      calendario = "variables nacionales colombianas construidas para etapa SARIMAX posterior",
      deteccion_atipicos = if (isTRUE(decisiones$ejecutar_tso)) "Chen-Liu activado; orden ARIMA fijo" else "Chen-Liu omitido explicitamente; serie sin ajustes; estado pendiente_no_ejecutada"
    ),
    version_R = as.character(getRversion()),
    paquetes = versiones_paquetes
  )

  archivo_fase <- file.path(carpeta_cache, "etapa_seleccion_modelo.rds")
  guardar_seguro <- function(objeto, destino) {
    temporal <- tempfile(pattern = ".cache_reconstruccion_", tmpdir = carpeta_cache,
                         fileext = ".rds")
    respaldo <- NULL
    on.exit({
      if (file.exists(temporal)) unlink(temporal)
      if (!is.null(respaldo) && file.exists(respaldo) && !file.exists(destino)) {
        file.rename(respaldo, destino)
      }
    }, add = TRUE)
    saveRDS(objeto, temporal, version = 3)
    if (file.exists(destino)) {
      respaldo <- tempfile(pattern = ".cache_respaldo_", tmpdir = carpeta_cache,
                           fileext = ".rds")
      if (!file.rename(destino, respaldo)) {
        stop("No se pudo respaldar la cache anterior antes de actualizarla: ",
             destino, call. = FALSE)
      }
    }
    if (!file.rename(temporal, destino)) {
      if (!is.null(respaldo) && file.exists(respaldo)) {
        file.rename(respaldo, destino)
        respaldo <- NULL
      }
      stop("No se pudo instalar la nueva cache en: ", destino, call. = FALSE)
    }
    if (!is.null(respaldo) && file.exists(respaldo)) unlink(respaldo)
    respaldo <- NULL
    invisible(TRUE)
  }

  fase <- NULL
  estado_cache_fase <- "calculada"
  if (!isTRUE(forzar) && file.exists(archivo_fase)) {
    cache_fase <- tryCatch(readRDS(archivo_fase), error = function(e) NULL)
    if (is.list(cache_fase) && identical(cache_fase$tipo, "ST5NEW_FASE_ETAPAS_0_3") &&
        identical(cache_fase$firma, firma_fase) && is.list(cache_fase$resultado)) {
      fase <- cache_fase$resultado
      estado_cache_fase <- "recuperada"
      message("Cache: se recuperan las etapas calculadas; no se repiten Box-Cox, EACF ni estimaciones CSS/ML.")
    }
  }
  if (is.null(fase)) {
    if (isTRUE(forzar)) message("Cache: recalculo solicitado de las etapas 0-3.")
    fase <- calcular_analisis(
      archivo = archivo_abs,
      fecha_corte = fecha_corte,
      fecha_intervencion = fecha_intervencion,
      frecuencia = frecuencia,
      decisiones = decisiones_fase
    )
    guardar_seguro(list(tipo = "ST5NEW_FASE_ETAPAS_0_3", firma = firma_fase,
                        fecha_generacion = Sys.time(), resultado = fase), archivo_fase)
  }

  # La eleccion unica del SARIMA se guarda fuera de esta cache, desde el menu
  # interactivo. Esta funcion no aprueba ni finaliza modelos automaticamente.
  attr(fase, "cache_estado") <- estado_cache_fase
  attr(fase, "archivo_fase") <- archivo_fase
  fase
}
