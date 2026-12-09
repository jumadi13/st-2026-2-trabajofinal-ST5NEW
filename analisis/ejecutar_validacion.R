# -----------------------------------------------------------------------------
# Punto de entrada oficial de la etapa 6.
# Ejecuta la validacion de los dos SARIMAX finalistas, ETS y naive estacional.
# Uso desde la raiz: Rscript analisis/ejecutar_validacion.R [--forzar]
# -----------------------------------------------------------------------------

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

opcion_anterior <- getOption("validacion_sarimax.n_workers")
ejecutar_validacion_con_dos_workers <- function() {
  on.exit(options(validacion_sarimax.n_workers = opcion_anterior), add = TRUE)
  options(validacion_sarimax.n_workers = 2L)
  source(file.path(raiz, "analisis", "ejecutar_validacion_cuatro_candidatos.R"),
         local = .GlobalEnv)
}
ejecutar_validacion_con_dos_workers()
