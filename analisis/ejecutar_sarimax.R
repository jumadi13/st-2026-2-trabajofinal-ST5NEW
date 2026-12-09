# -----------------------------------------------------------------------------
# Ejecutar etapas 4-5 SARIMAX.
# Requiere que las etapas 0-3 ya estén guardadas en salidas/fase_etapas_0_3.rds.
# No vuelve a estimar Box-Cox, integración ni los modelos SARIMA anteriores.
# Uso: source("analisis/ejecutar_sarimax.R")
#      Rscript analisis/ejecutar_sarimax.R [--forzar]
# -----------------------------------------------------------------------------

argumentos <- commandArgs(trailingOnly = FALSE)
archivo_script <- sub("^--file=", "", argumentos[grepl("^--file=", argumentos)])
if (length(archivo_script) == 1L && nzchar(archivo_script)) {
  raiz <- normalizePath(file.path(dirname(archivo_script), ".."),
                        winslash = "/", mustWork = TRUE)
} else if (file.exists(file.path(getwd(), "README.md")) && dir.exists(file.path(getwd(), "R"))) {
  raiz <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
} else {
  stop("Ejecute este archivo desde la raíz del repositorio.", call. = FALSE)
}

archivos_R <- sort(list.files(file.path(raiz, "R"), pattern = "\\.R$", full.names = TRUE))
for (archivo_R in archivos_R) sys.source(archivo_R, envir = .GlobalEnv)
archivo_funciones <- file.path(raiz, "analisis", "funciones_sarimax.R")
sys.source(archivo_funciones, envir = .GlobalEnv)

paquetes_requeridos <- c("forecast", "TSA")
faltantes <- paquetes_requeridos[!vapply(paquetes_requeridos, requireNamespace,
                                         logical(1), quietly = TRUE)]
if (length(faltantes)) {
  stop("Instale los paquetes requeridos antes de continuar: ",
       paste(faltantes, collapse = ", "), call. = FALSE)
}

archivo_base <- file.path(raiz, "salidas", "fase_etapas_0_3.rds")
if (!file.exists(archivo_base)) {
  stop(paste0(
    "No existe salidas/fase_etapas_0_3.rds. Ejecute primero ",
    "source(\"analisis/ejecutar_analisis.R\") desde la raíz del proyecto."
  ), call. = FALSE)
}
resultado_base <- readRDS(archivo_base)
if (!is.list(resultado_base) ||
    !identical(resultado_base$estado, "seleccion_pendiente")) {
  stop("El archivo fase_etapas_0_3.rds no contiene la fase intermedia esperada.",
       call. = FALSE)
}

config_env <- new.env(parent = .GlobalEnv)
sys.source(file.path(raiz, "config", "decisiones_sarimax.R"), envir = config_env)
if (!exists("decisiones_sarimax", envir = config_env, inherits = FALSE)) {
  stop("config/decisiones_sarimax.R debe definir 'decisiones_sarimax'.",
       call. = FALSE)
}
decisiones <- config_env$decisiones_sarimax

archivo_resultado <- file.path(raiz, "salidas", "etapas_4_5_sarimax.rds")
archivos_firma <- c(
  archivo_base, archivos_R, archivo_funciones,
  file.path(raiz, "analisis", "ejecutar_sarimax.R"),
  file.path(raiz, "config", "decisiones_sarimax.R")
)
hashes <- unname(tools::md5sum(archivos_firma))
if (anyNA(hashes)) stop("No fue posible calcular la firma de la etapa SARIMAX.")
paquetes_firma <- c("forecast", "TSA")
versiones <- vapply(paquetes_firma, function(pkg) {
  as.character(utils::packageVersion(pkg))
}, character(1))
firma <- list(
  version = 1L,
  archivos = stats::setNames(hashes, basename(archivos_firma)),
  decisiones = decisiones,
  paquetes = versiones,
  version_R = as.character(getRversion())
)

forzar <- "--forzar" %in% commandArgs(trailingOnly = TRUE) ||
  isTRUE(getOption("st5.sarimax.force", FALSE))
resultado_sarimax <- NULL
if (!forzar && file.exists(archivo_resultado)) {
  cache <- tryCatch(readRDS(archivo_resultado), error = function(e) NULL)
  if (is.list(cache) && identical(cache$firma, firma) &&
      is.list(cache$resultado) &&
      identical(cache$resultado$estado, "etapas_4_5_completadas")) {
    resultado_sarimax <- cache$resultado
    message("SARIMAX: se recuperan las etapas 4-5 de la caché; no se repiten las estimaciones.")
  }
}

if (is.null(resultado_sarimax)) {
  message("ETAPA 4: preparación de regresores e identificación SARIMAX.")
  message("ETAPA 5: comparación CSS, reestimación ML y diagnóstico de candidatos.")
  resultado_sarimax <- ejecutar_etapas_4_5_sarimax(resultado_base, decisiones)
  carpeta <- dirname(archivo_resultado)
  temporal <- tempfile(pattern = ".cache_sarimax_", tmpdir = carpeta, fileext = ".rds")
  reemplazar_cache <- function(origen, destino) {
    respaldo <- NULL
    if (file.exists(destino)) {
      respaldo <- tempfile(pattern = ".respaldo_sarimax_", tmpdir = dirname(destino),
                           fileext = ".rds")
      if (!file.rename(destino, respaldo)) {
        stop("No se pudo respaldar la caché SARIMAX anterior.", call. = FALSE)
      }
    }
    if (!file.rename(origen, destino)) {
      if (!is.null(respaldo) && file.exists(respaldo)) file.rename(respaldo, destino)
      stop("No se pudo instalar la nueva caché de etapas 4-5 en salidas/.", call. = FALSE)
    }
    if (!is.null(respaldo) && file.exists(respaldo)) unlink(respaldo)
    invisible(TRUE)
  }
  tryCatch({
    saveRDS(list(firma = firma, fecha_generacion = Sys.time(),
                 resultado = resultado_sarimax), temporal, version = 3)
    reemplazar_cache(temporal, archivo_resultado)
  }, finally = {
    if (file.exists(temporal)) unlink(temporal)
  })
  message("SARIMAX: resultados y caché guardados.")
}

exportar_resultados_sarimax(resultado_sarimax, raiz)
cat("\n============================================================\n")
cat("ETAPAS 4 Y 5: SARIMAX COMPLETADAS\n")
cat("============================================================\n")
cat("Lambda Box-Cox:", resultado_sarimax$lambda, "\n")
cat("d =", resultado_sarimax$d, " | D =",
    paste(resultado_sarimax$D, collapse = " y "),
    " | s =", resultado_sarimax$periodo, "\n")
cat("Regresores retenidos por rama:\n")
print(resultado_sarimax$etapa4$matrices_xreg$resumen[, c(
  "rama", "n_regresores_calendario_retenidos", "numero_columnas_modelo",
  "columnas_descartadas", "rango", "condicion_estandarizada"
)], row.names = FALSE)
cat("\nResumen de estimación y diagnósticos:\n")
print(resultado_sarimax$etapa5$resumen_ramas, row.names = FALSE)
cat("\nLos resultados detallados están en salidas/etapa4_* y salidas/etapa5_*.")
cat("\nCaché: salidas/etapas_4_5_sarimax.rds\n")
cat("No se aprueba automáticamente un modelo; revise los finalistas por rama y sus diagnósticos.\n")
