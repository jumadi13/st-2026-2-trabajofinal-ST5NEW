# -----------------------------------------------------------------------------
# Normalizar llamadas guardadas en los RDS de identificacion de atipicos.
# No reestima modelos ni vuelve a ejecutar Chen-Liu: solo normaliza la cabeza
# de fit$call a symbol `arima`, conservando x, xreg, coeficientes y covarianzas.
# Crea una copia de seguridad antes de escribir cada RDS.
# Uso desde la raiz: source("analisis/normalizar_llamadas_atipicos.R")
# -----------------------------------------------------------------------------

raiz <- if (file.exists("README.md") && dir.exists("R")) {
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
} else {
  stop("Ejecute este script desde la raiz del repositorio.", call. = FALSE)
}

carpeta <- file.path(raiz, "salidas", "identificacion_atipicos_sarimax_d1")
archivos <- c(
  file.path(carpeta, "SARIMAX_1_1_1_0_0_1_resultado.rds"),
  file.path(carpeta, "SARIMAX_1_1_1_1_0_0_resultado.rds"),
  file.path(carpeta, "identificacion_atipicos_finalistas.rds")
)
archivos <- archivos[file.exists(archivos)]
if (!length(archivos)) stop("No se encontraron objetos RDS de Chen-Liu.", call. = FALSE)

normalizar_fit <- function(fit) {
  if (is.null(fit)) return(fit)
  if (is.null(fit$call) || !is.call(fit$call)) {
    stop("Un ajuste guardado no contiene una llamada R valida; no se modifica el RDS.", call. = FALSE)
  }
  fit$call[[1L]] <- as.name("arima")
  if (!identical(as.character(fit$call[[1L]]), "arima")) {
    stop("No se pudo normalizar la llamada guardada.", call. = FALSE)
  }
  fit
}

normalizar_deteccion <- function(det) {
  if (is.null(det$ajuste)) return(det)
  ajuste <- det$ajuste
  if (!is.null(ajuste$fit0)) ajuste$fit0 <- normalizar_fit(ajuste$fit0)
  if (!is.null(ajuste$fit)) ajuste$fit <- normalizar_fit(ajuste$fit)
  det$ajuste <- ajuste
  det
}

marca <- format(Sys.time(), "%Y%m%d_%H%M%S")
respaldo <- file.path(carpeta, paste0("historico_objetos_antes_compactacion_", marca))
dir.create(respaldo, recursive = TRUE, showWarnings = FALSE)

for (archivo in archivos) {
  destino <- file.path(respaldo, basename(archivo))
  if (!file.copy(archivo, destino, overwrite = FALSE)) {
    stop("No se pudo crear la copia de seguridad de ", basename(archivo), call. = FALSE)
  }
  objeto <- readRDS(archivo)
  if (!is.null(objeto$deteccion)) {
    objeto$deteccion <- normalizar_deteccion(objeto$deteccion)
    if (!is.null(objeto$deteccion$modelo_ajustado)) {
      objeto$deteccion$modelo_ajustado <- normalizar_fit(objeto$deteccion$modelo_ajustado)
    }
  }
  if (!is.null(objeto$resultados) && is.list(objeto$resultados)) {
    for (id in names(objeto$resultados)) {
      if (!is.null(objeto$resultados[[id]]$deteccion)) {
        objeto$resultados[[id]]$deteccion <- normalizar_deteccion(objeto$resultados[[id]]$deteccion)
        if (!is.null(objeto$resultados[[id]]$deteccion$modelo_ajustado)) {
          objeto$resultados[[id]]$deteccion$modelo_ajustado <-
            normalizar_fit(objeto$resultados[[id]]$deteccion$modelo_ajustado)
        }
      }
    }
  }
  saveRDS(objeto, archivo, version = 3)
  message("Llamadas normalizadas sin reestimacion: ", basename(archivo))
}
message("Copias previas conservadas en: ", respaldo)
