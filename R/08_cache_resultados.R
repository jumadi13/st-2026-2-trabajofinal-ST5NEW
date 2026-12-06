# -----------------------------------------------------------------------------
# 08_cache_resultados.R
# Cache por etapas: conserva el analisis intermedio mientras el usuario decide.
# -----------------------------------------------------------------------------

#' Ejecutar o reanudar el flujo secuencial del analisis
#'
#' La primera fase produce candidatos condicionados por EACF, estima los dos
#' finalistas y entrega sus diagnosticos. Si modelo_final es NULL, el proceso
#' queda en seleccion_pendiente. Al especificar el nombre exacto del finalista,
#' se recupera la fase intermedia guardada y solo se ejecuta la deteccion final.
#'
#' @param archivo Ruta al archivo de datos.
#' @param fecha_corte Fecha maxima incluida o NULL.
#' @param fecha_intervencion Fecha de intervencion conocida.
#' @param frecuencia Periodo estacional.
#' @param decisiones Lista de decisiones manuales.
#' @param carpeta_cache Carpeta para los archivos RDS.
#' @param forzar Si TRUE, recalcula tambien la fase intermedia.
#' @return Objeto pendiente o analisis finalizado.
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
    stop("No se encontraron funciones .R para construir la firma de cache.",
         call. = FALSE)
  }
  if (is.null(carpeta_cache)) carpeta_cache <- file.path(raiz_proyecto, "salidas")
  if (!dir.exists(carpeta_cache)) {
    dir.create(carpeta_cache, recursive = TRUE, showWarnings = FALSE)
  }

  hashes <- unname(tools::md5sum(c(archivo_abs, archivos_R)))
  if (anyNA(hashes)) stop("No fue posible calcular la firma MD5.", call. = FALSE)
  paquetes_firma <- c("forecast", "readxl", "urca", "TSA", "uroot", "tsoutliers")
  versiones_paquetes <- vapply(paquetes_firma, function(pkg) {
    if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else
      "no instalado"
  }, character(1))

  decisiones_fase <- decisiones
  decisiones_fase$modelo_final <- NULL
  firma_fase <- list(
    version_cache = 7L,
    md5_datos = hashes[1L],
    md5_scripts = stats::setNames(hashes[-1L], basename(archivos_R)),
    fecha_corte = if (is.null(fecha_corte)) NA_character_ else as.character(as.Date(fecha_corte)),
    fecha_intervencion = as.character(as.Date(fecha_intervencion)),
    frecuencia = as.integer(frecuencia),
    decisiones = decisiones_fase,
    version_R = as.character(getRversion()),
    paquetes = versiones_paquetes
  )

  archivo_fase <- file.path(carpeta_cache, "etapa_seleccion_modelo.rds")
  archivo_final <- file.path(carpeta_cache, "resultados_analisis.rds")
  firma_final <- list(fase = firma_fase, modelo_final = decisiones$modelo_final)

  guardar_seguro <- function(objeto, destino) {
    temporal <- tempfile(pattern = ".cache_analisis_", tmpdir = carpeta_cache,
                         fileext = ".rds")
    on.exit(if (file.exists(temporal)) unlink(temporal), add = TRUE)
    saveRDS(objeto, temporal, version = 3)
    if (file.exists(destino)) unlink(destino)
    if (!file.rename(temporal, destino)) {
      if (!file.copy(temporal, destino, overwrite = TRUE)) {
        stop("No se pudo guardar la cache en: ", destino, call. = FALSE)
      }
    }
    invisible(TRUE)
  }

  fase <- NULL
  estado_cache_fase <- "calculada"
  if (!isTRUE(forzar) && file.exists(archivo_fase)) {
    cache_fase <- tryCatch(readRDS(archivo_fase), error = function(e) NULL)
    if (is.list(cache_fase) && identical(cache_fase$tipo, "ST5NEW_FASE_SELECCION") &&
        identical(cache_fase$firma, firma_fase) && is.list(cache_fase$resultado)) {
      fase <- cache_fase$resultado
      estado_cache_fase <- "recuperada"
      message("Cache: se recupera la fase intermedia; no se repiten EACF ni estimaciones CSS/ML.")
    }
  }
  if (is.null(fase)) {
    if (isTRUE(forzar)) message("Cache: recalculo solicitado; se reconstruye la fase intermedia.")
    fase <- calcular_analisis(
      archivo = archivo_abs,
      fecha_corte = fecha_corte,
      fecha_intervencion = fecha_intervencion,
      frecuencia = frecuencia,
      decisiones = decisiones_fase
    )
    guardar_seguro(list(tipo = "ST5NEW_FASE_SELECCION", firma = firma_fase,
                        fecha_generacion = Sys.time(), resultado = fase), archivo_fase)
  }

  if (is.null(decisiones$modelo_final) || !nzchar(decisiones$modelo_final)) {
    attr(fase, "cache_estado") <- estado_cache_fase
    attr(fase, "archivo_fase") <- archivo_fase
    return(fase)
  }

  if (!isTRUE(forzar) && file.exists(archivo_final)) {
    cache_final <- tryCatch(readRDS(archivo_final), error = function(e) NULL)
    if (is.list(cache_final) && identical(cache_final$tipo, "ST5NEW_ANALISIS_FINAL") &&
        identical(cache_final$firma, firma_final) && is.list(cache_final$resultado)) {
      resultado <- cache_final$resultado
      attr(resultado, "cache_estado") <- "final_recuperado"
      return(resultado)
    }
  }

  resultado <- finalizar_analisis(fase, modelo_elegido = decisiones$modelo_final)
  guardar_seguro(list(tipo = "ST5NEW_ANALISIS_FINAL", firma = firma_final,
                      fecha_generacion = Sys.time(), resultado = resultado), archivo_final)
  attr(resultado, "cache_estado") <- if (estado_cache_fase == "recuperada") {
    "fase_recuperada_y_finalizada"
  } else "final_calculado"
  resultado
}
