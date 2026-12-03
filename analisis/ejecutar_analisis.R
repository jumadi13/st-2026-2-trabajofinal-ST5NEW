# -----------------------------------------------------------------------------
# Script maestro para ejecutar el analisis completo de la serie.
# Ejecutar desde la raiz del repositorio: Rscript analisis/ejecutar_analisis.R
# No modifica el directorio de trabajo ni utiliza rutas absolutas.
# -----------------------------------------------------------------------------

argumentos <- commandArgs(trailingOnly = FALSE)
archivo_script <- sub("^--file=", "", argumentos[grepl("^--file=", argumentos)])
if (length(archivo_script) == 1L && nzchar(archivo_script)) {
  raiz <- normalizePath(file.path(dirname(archivo_script), ".."),
                        winslash = "/", mustWork = TRUE)
} else if (file.exists(file.path(getwd(), "README.md")) &&
           dir.exists(file.path(getwd(), "R"))) {
  raiz <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
} else {
  stop("Ejecute este archivo desde la raiz del repositorio.", call. = FALSE)
}

archivos_R <- sort(list.files(file.path(raiz, "R"), pattern = "\\.R$",
                              full.names = TRUE))
if (length(archivos_R) == 0L) stop("No se encontraron funciones en R/.")
for (f in archivos_R) sys.source(f, envir = .GlobalEnv)

archivo_datos <- file.path(raiz, "datos", "incidentes_viales_motos.xlsx")
forzar <- "--forzar" %in% commandArgs(trailingOnly = TRUE)
resultado <- ejecutar_analisis(
  archivo = archivo_datos,
  fecha_corte = NULL,
  fecha_intervencion = as.Date("2020-03-21"),
  frecuencia = 7,
  forzar = forzar
)

guardar_figuras_analisis(resultado, carpeta = file.path(raiz, "figs"))
dir.create(file.path(raiz, "salidas"), showWarnings = FALSE, recursive = TRUE)

archivos_salida <- list(
  comparacion_modelos = resultado$comparacion_modelos$tabla,
  parametros_modelo = resultado$tabla_parametros,
  ljung_box = resultado$ljung_box,
  resumen_datos = resultado$datos$resumen,
  boxcox = resultado$boxcox$tabla,
  intervencion = resultado$intervencion$tabla,
  integracion_regular = resultado$integracion$regular,
  integracion_estacional = resultado$integracion$estacional,
  pruebas_nivel = resultado$pruebas_nivel,
  pruebas_diferenciada = resultado$pruebas_diferenciada,
  candidatos_atipicos = resultado$atipicos$mayores,
  sobreajuste = resultado$sobreajuste
)
for (nombre in names(archivos_salida)) {
  utils::write.csv(
    archivos_salida[[nombre]],
    file.path(raiz, "salidas", paste0(nombre, ".csv")),
    row.names = FALSE, fileEncoding = "UTF-8"
  )
}

raices <- resultado$raices
partes_raices <- list()
if (length(raices$modulos_AR) > 0) {
  partes_raices[[length(partes_raices) + 1L]] <- data.frame(
    componente = "AR", modulo = raices$modulos_AR
  )
}
if (length(raices$modulos_MA) > 0) {
  partes_raices[[length(partes_raices) + 1L]] <- data.frame(
    componente = "MA", modulo = raices$modulos_MA
  )
}
tabla_raices <- if (length(partes_raices)) do.call(rbind, partes_raices) else
  data.frame(componente = character(), modulo = numeric())
utils::write.csv(tabla_raices, file.path(raiz, "salidas", "raices.csv"),
                 row.names = FALSE, fileEncoding = "UTF-8")

writeLines(capture.output(utils::sessionInfo()),
           con = file.path(raiz, "sesion-info.txt"), useBytes = TRUE)

cat("Analisis terminado.\n")
cat("Estado del cache:", attr(resultado, "cache_estado"), "\n")
cat("Periodo:", as.character(min(resultado$datos$fechas)), "a",
    as.character(max(resultado$datos$fechas)), "\n")
cat("d =", resultado$d, "; D =", resultado$D, "\n")
cat("Modelo seleccionado por BIC:",
    resultado$comparacion_modelos$tabla$modelo[
      which.min(resultado$comparacion_modelos$tabla$BIC)
    ], "\n")
cat("Figuras y tablas guardadas en figs/ y salidas/.\n")
