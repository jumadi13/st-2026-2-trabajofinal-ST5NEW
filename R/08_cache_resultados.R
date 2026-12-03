# -----------------------------------------------------------------------------
# 08_cache_resultados.R
# Cache persistente para evitar repetir estimaciones si nada relevante cambia.
# -----------------------------------------------------------------------------

#' Ejecutar el analisis y reutilizar resultados cuando siguen vigentes
#'
#' La primera ejecucion guarda el objeto completo en
#' salidas/resultados_analisis.rds. Las siguientes comprueban los datos,
#' el codigo R, los parametros y el entorno antes de reutilizarlo.
#'
#' Si existe un archivo de resultados de la estructura anterior, se migra una
#' sola vez cuando coinciden los datos, las fechas, la frecuencia y el entorno.
#' Esta migracion conserva el ajuste ya calculado y no vuelve a estimar modelos.
#'
#' @param archivo Ruta al archivo Excel original.
#' @param fecha_corte Fecha maxima incluida o NULL.
#' @param fecha_intervencion Fecha candidata de intervencion.
#' @param frecuencia Periodo estacional de la serie.
#' @param archivo_cache Ruta opcional del archivo RDS de cache.
#' @param forzar Si TRUE, ignora el cache y vuelve a estimar todo.
#' @return Lista con los resultados del analisis y un atributo de estado del cache.
ejecutar_analisis <- function(archivo,
                              fecha_corte = NULL,
                              fecha_intervencion = as.Date("2020-03-21"),
                              frecuencia = 7,
                              archivo_cache = NULL,
                              forzar = FALSE) {
  if (!file.exists(archivo)) {
    stop("No se encontro el archivo de datos: ", archivo, call. = FALSE)
  }

  archivo_abs <- normalizePath(archivo, winslash = "/", mustWork = TRUE)
  raiz_proyecto <- dirname(dirname(archivo_abs))
  carpeta_R <- file.path(raiz_proyecto, "R")
  archivos_R <- sort(list.files(carpeta_R, pattern = "\\.R$", full.names = TRUE))
  if (!length(archivos_R)) {
    stop("No se encontraron funciones .R para construir la firma del cache.",
         call. = FALSE)
  }

  if (is.null(archivo_cache) || !nzchar(archivo_cache)) {
    archivo_cache <- file.path(raiz_proyecto, "salidas", "resultados_analisis.rds")
  }
  carpeta_cache <- dirname(archivo_cache)
  if (!dir.exists(carpeta_cache)) {
    dir.create(carpeta_cache, recursive = TRUE, showWarnings = FALSE)
  }

  normalizar_fecha <- function(x) {
    if (is.null(x) || length(x) == 0L || is.na(x[1])) return(NA_character_)
    as.character(as.Date(x[1]))
  }

  hashes <- unname(tools::md5sum(c(archivo_abs, archivos_R)))
  if (anyNA(hashes)) {
    stop("No fue posible calcular la firma MD5 de los datos o de las funciones R.",
         call. = FALSE)
  }
  hashes_scripts <- stats::setNames(hashes[-1L], basename(archivos_R))

  paquetes_firma <- c("forecast", "readxl", "urca", "tseries", "TSA")
  versiones_paquetes <- vapply(paquetes_firma, function(pkg) {
    if (requireNamespace(pkg, quietly = TRUE)) {
      as.character(utils::packageVersion(pkg))
    } else {
      "no instalado"
    }
  }, character(1))

  firma <- list(
    version_cache = 2L,
    md5_datos = hashes[1L],
    md5_scripts = hashes_scripts,
    fecha_corte = normalizar_fecha(fecha_corte),
    fecha_intervencion = normalizar_fecha(fecha_intervencion),
    frecuencia = as.integer(frecuencia),
    version_R = as.character(getRversion()),
    paquetes = versiones_paquetes
  )

  guardar_objeto_cache <- function(resultado) {
    objeto <- list(
      tipo = "ST5NEW_CACHE_ANALISIS",
      firma = firma,
      fecha_generacion = Sys.time(),
      resultado = resultado
    )
    temporal <- tempfile(pattern = ".resultados_analisis_",
                         tmpdir = carpeta_cache, fileext = ".rds")
    ok <- tryCatch({
      saveRDS(objeto, temporal, version = 3)
      TRUE
    }, error = function(e) {
      warning("No se pudo guardar el archivo de cache: ", conditionMessage(e),
              call. = FALSE)
      FALSE
    })
    if (!ok) return(FALSE)
    if (file.exists(archivo_cache)) unlink(archivo_cache)
    movido <- file.rename(temporal, archivo_cache)
    if (!movido) {
      movido <- file.copy(temporal, archivo_cache, overwrite = TRUE)
      unlink(temporal)
    }
    isTRUE(movido)
  }

  if (!isTRUE(forzar) && file.exists(archivo_cache)) {
    cache_guardado <- tryCatch(readRDS(archivo_cache), error = function(e) NULL)
    cache_con_resultado <- is.list(cache_guardado) &&
      is.list(cache_guardado$firma) && is.list(cache_guardado$resultado)

    if (cache_con_resultado) {
      firma_anterior <- cache_guardado$firma
      cache_actual <- identical(cache_guardado$tipo, "ST5NEW_CACHE_ANALISIS") &&
        identical(firma_anterior, firma)

      if (cache_actual) {
        message("Cache: se reutilizan los resultados guardados; no se reestiman los modelos.")
        resultado <- cache_guardado$resultado
        attr(resultado, "cache_estado") <- "recuperado"
        return(resultado)
      }

      # Migracion unica: conserva resultados previos si los datos, los
      # parametros y el entorno coinciden. Las huellas del codigo se actualizan
      # al guardar el nuevo formato; para recalcular, usar forzar = TRUE.
      cache_compatible <- identical(firma_anterior$md5_datos, firma$md5_datos) &&
        identical(firma_anterior$fecha_corte, firma$fecha_corte) &&
        identical(firma_anterior$fecha_intervencion, firma$fecha_intervencion) &&
        identical(as.integer(firma_anterior$frecuencia), firma$frecuencia) &&
        identical(firma_anterior$version_R, firma$version_R) &&
        identical(firma_anterior$paquetes, firma$paquetes)

      if (cache_compatible) {
        resultado <- cache_guardado$resultado
        guardado <- guardar_objeto_cache(resultado)
        message("Cache: se conservaron y migraron los resultados ya calculados.")
        attr(resultado, "cache_estado") <- if (guardado) "migrado" else "recuperado_legacy"
        return(resultado)
      }
    }
    message("Cache: los resultados no corresponden a los datos o parametros actuales; se recalculara el analisis.")
  } else if (isTRUE(forzar)) {
    message("Cache: se solicito un recalculo completo.")
  } else {
    message("Cache: no hay resultados guardados; se calculara el analisis por primera vez.")
  }

  resultado <- calcular_analisis(
    archivo = archivo_abs,
    fecha_corte = fecha_corte,
    fecha_intervencion = fecha_intervencion,
    frecuencia = frecuencia
  )

  if (guardar_objeto_cache(resultado)) {
    message("Cache: resultados guardados en ", archivo_cache)
  } else {
    warning("El analisis termino, pero no se pudo guardar el cache en: ",
            archivo_cache, call. = FALSE)
  }
  attr(resultado, "cache_estado") <- "calculado"
  resultado
}
