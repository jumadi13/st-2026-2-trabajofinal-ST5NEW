# -----------------------------------------------------------------------------
# Lanzador de la etapa 6 con 4 procesos trabajadores.
# Ejecuta exactamente el mismo protocolo; solo cambia el paralelismo.
# Uso desde la raiz:
#   Rscript analisis/ejecutar_validacion_4_workers.R [--forzar]
#   source("analisis/ejecutar_validacion_4_workers.R")
# -----------------------------------------------------------------------------

ejecutar_validacion_con_workers <- function(n) {
  opcion_anterior <- getOption("validacion_sarimax.n_workers")
  on.exit(options(validacion_sarimax.n_workers = opcion_anterior), add = TRUE)
  options(validacion_sarimax.n_workers = as.integer(n))

  argumentos <- commandArgs(trailingOnly = FALSE)
  archivo_script <- sub("^--file=", "", argumentos[grepl("^--file=", argumentos)])
  if (length(archivo_script) == 1L && nzchar(archivo_script)) {
    raiz <- normalizePath(file.path(dirname(archivo_script), ".."),
                          winslash = "/", mustWork = TRUE)
  } else if (file.exists(file.path(getwd(), "README.md")) && dir.exists(file.path(getwd(), "R"))) {
    raiz <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  } else {
    stop("Ejecute este archivo desde la raiz del repositorio.", call. = FALSE)
  }

  source(file.path(raiz, "analisis", "ejecutar_validacion_cuatro_candidatos.R"),
         local = .GlobalEnv)
}

ejecutar_validacion_con_workers(4L)
