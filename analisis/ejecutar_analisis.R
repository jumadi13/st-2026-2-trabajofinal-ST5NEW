# -----------------------------------------------------------------------------
# Ejecutar etapas 0-3: datos, calendario, integracion e identificacion EACF.
# El resultado queda en seleccion_pendiente hasta que el analista use el menu.
# Este script NO elige un modelo, NO ejecuta TSO final y NO corre validacion.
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

archivos_R <- sort(list.files(file.path(raiz, "R"), pattern = "\\.R$", full.names = TRUE))
if (!length(archivos_R)) stop("No se encontraron funciones en R/.", call. = FALSE)
for (f in archivos_R) sys.source(f, envir = .GlobalEnv)

archivo_config <- file.path(raiz, "config", "decisiones_analisis.R")
config_env <- new.env(parent = .GlobalEnv)
sys.source(archivo_config, envir = config_env)
if (!exists("decisiones_analisis", envir = config_env, inherits = FALSE)) {
  stop("El archivo de configuracion debe definir 'decisiones_analisis'.", call. = FALSE)
}

archivo_datos <- file.path(raiz, "datos", "incidentes_viales_motos.xlsx")
forzar <- "--forzar" %in% commandArgs(trailingOnly = TRUE) ||
  isTRUE(getOption("st5.force", FALSE))
resultado <- ejecutar_analisis(
  archivo = archivo_datos,
  fecha_corte = NULL,
  fecha_intervencion = as.Date("2020-03-21"),
  frecuencia = 7,
  decisiones = config_env$decisiones_analisis,
  forzar = forzar
)

if (!identical(resultado$estado, "seleccion_pendiente")) {
  stop("Las etapas 0-3 deben quedar en estado seleccion_pendiente.", call. = FALSE)
}

carpeta_salidas <- file.path(raiz, "salidas")
carpeta_figuras <- file.path(raiz, "figs")
dir.create(carpeta_salidas, recursive = TRUE, showWarnings = FALSE)
dir.create(carpeta_figuras, recursive = TRUE, showWarnings = FALSE)
guardar_figuras_analisis(resultado, carpeta = carpeta_figuras)

escribir_csv <- function(objeto, nombre) {
  if (is.null(objeto)) return(invisible(NULL))
  utils::write.csv(objeto,
    file.path(carpeta_salidas, paste0(nombre, ".csv")),
    row.names = FALSE, fileEncoding = "UTF-8"
  )
  invisible(NULL)
}

# Datos, Box-Cox, pruebas de integración y variables del calendario colombiano.
escribir_csv(resultado$datos$resumen, "resumen_datos_reconstruccion")
escribir_csv(resultado$boxcox$tabla, "boxcox_reconstruccion")
escribir_csv(resultado$integracion_pre$regular, "integracion_inicial_regular")
escribir_csv(resultado$integracion_pre$estacional, "integracion_inicial_estacional")
escribir_csv(resultado$integracion$regular, "integracion_final_regular")
escribir_csv(resultado$integracion$estacional, "integracion_final_estacional")
escribir_csv(resultado$integracion$hegy, "hegy_final")
escribir_csv(resultado$integracion$acf_pacf_estacional, "acf_pacf_estacional_integracion")
escribir_csv(resultado$integracion$acf_pacf_final, "acf_pacf_integracion_final")
escribir_csv(resultado$calendario_colombia, "calendario_colombia")
escribir_csv(resultado$xreg_calendario, "xreg_calendario_colombia")
escribir_csv(resultado$prueba_dias_semana, "prueba_f_dias_semana_exploratoria")
escribir_csv(data.frame(
  parametro = names(resultado$ajuste_dia_semana_pre$coeficientes),
  estimacion = as.numeric(resultado$ajuste_dia_semana_pre$coeficientes),
  stringsAsFactors = FALSE
), "ajuste_deterministico_dia_semana_pre")

# Identificación y comparaciones independientes para cada alternativa D.
origenes_eacf <- do.call(rbind, lapply(c("D0", "D1"), function(rama) {
  cand <- resultado$candidatos_por_D[[rama]]
  data.frame(
    rama = rama,
    respaldo_activado = isTRUE(cand$respaldo_activado),
    minimo_x_triangular_observado = cand$minimo_x_observado,
    pares_eacf = paste(paste0("(", cand$pares_eacf$p, ",", cand$pares_eacf$q, ")"),
                       collapse = "; "),
    origen_pares = cand$origen_pares,
    stringsAsFactors = FALSE
  )
}))
escribir_csv(origenes_eacf, "origen_pares_eacf_por_D")

for (D_i in resultado$D_opciones) {
  rama <- paste0("D", D_i)
  ident <- resultado$identificacion_por_D[[rama]]
  cand <- resultado$candidatos_por_D[[rama]]
  cmp <- resultado$comparaciones_por_D[[rama]]
  sufijo <- rama

  simbolos <- as.data.frame(ident$eacf_simbolos, stringsAsFactors = FALSE,
                            check.names = FALSE)
  simbolos <- cbind(p = seq_len(nrow(simbolos)) - 1L, simbolos)
  escribir_csv(simbolos, paste0("eacf_simbolos_", sufijo))
  escribir_csv(resumen_acf_pacf(resultado$serie_estacionaria_por_D[[rama]],
                                seq_len(min(4L * resultado$frecuencia,
                                            length(resultado$serie_estacionaria_por_D[[rama]]) - 1L))),
               paste0("acf_pacf_", sufijo))
  escribir_csv(cand$diagnostico_ventanas, paste0("ventanas_eacf_", sufijo))
  escribir_csv(cand$pares_eacf, paste0("pares_eacf_", sufijo))
  serie_eacf <- data.frame(
    indice = seq_along(resultado$serie_identificacion_por_D[[rama]]),
    valor = as.numeric(resultado$serie_identificacion_por_D[[rama]]),
    stringsAsFactors = FALSE
  )
  escribir_csv(serie_eacf, paste0("serie_entrada_eacf_", sufijo))
  escribir_csv(cand$tabla_estacional, paste0("firma_estacional_", sufijo))
  escribir_csv(cand$rejilla_estacional, paste0("rejilla_estacional_", sufijo))
  escribir_csv(cand$candidatos, paste0("candidatos_eacf_", sufijo))
  escribir_csv(cmp$tabla, paste0("comparacion_modelos_", sufijo))
  escribir_csv(cmp$finalistas, paste0("finalistas_modelos_", sufijo))
}

# Tabla combinada solo para consulta; AIC/BIC no se ordenan entre D diferentes.
escribir_csv(resultado$comparacion_modelos$tabla, "comparacion_modelos_D0_D1")
escribir_csv(resultado$comparacion_modelos$finalistas, "cuatro_candidatos_iniciales")
escribir_csv(resultado$resumen_finalistas, "diagnostico_cuatro_candidatos")
escribir_csv(resultado$intervencion$tabla, "estado_intervencion")
if (identical(resultado$atipicos_preliminares$estado_deteccion,
              "pendiente_no_ejecutada")) {
  archivo_preliminares <- file.path(carpeta_salidas, "atipicos_preliminares.csv")
  archivo_log_preliminar <- file.path(carpeta_salidas, "registro_atipicos_preliminares.log")
  if (file.exists(archivo_preliminares)) unlink(archivo_preliminares)
  if (file.exists(archivo_log_preliminar)) unlink(archivo_log_preliminar)
} else {
  escribir_csv(resultado$atipicos_preliminares$tabla, "atipicos_preliminares")
}
escribir_csv(resultado$candidatos_pre$pares_eacf, "pares_eacf_provisionales")
escribir_csv(resultado$candidatos_pre$diagnostico_ventanas, "ventanas_eacf_provisionales")
escribir_csv(resultado$candidatos_pre$candidatos, "candidatos_provisionales")
escribir_csv(resultado$comparacion_pre$tabla, "comparacion_modelos_provisionales")

# La decisión determinística se informa separadamente para cada rama D.
filas_constante <- lapply(c("D0", "D1"), function(rama) {
  z <- resultado$decision_constante_por_D[[rama]]
  data.frame(
    rama = rama, d = 0L, D = as.integer(sub("D", "", rama)),
    incluir_componente_deterministico = z$incluir,
    metodo = z$metodo, estadistico = z$estadistico,
    error_estandar = z$error_estandar, h = z$h,
    explicacion = z$explicacion, stringsAsFactors = FALSE
  )
})
filas_constante <- do.call(rbind, filas_constante)
escribir_csv(filas_constante, "decision_constante_por_D")

# Diagnósticos detallados de los cuatro candidatos de la primera tanda.
for (nombre in names(resultado$diagnosticos_finalistas)) {
  dg <- resultado$diagnosticos_finalistas[[nombre]]
  if (is.null(dg)) next
  sufijo <- gsub("[^A-Za-z0-9_-]", "_", nombre)
  escribir_csv(dg$parametros, paste0("finalista_parametros_", sufijo))
  escribir_csv(dg$acf_residuos, paste0("finalista_acf_", sufijo))
  escribir_csv(dg$ljung_box, paste0("finalista_ljung_box_", sufijo))
  escribir_csv(dg$normalidad, paste0("finalista_normalidad_", sufijo))
  escribir_csv(dg$resumen, paste0("finalista_resumen_", sufijo))
  raices <- dg$raices
  partes <- list()
  if (length(raices$raices_AR)) partes[[length(partes) + 1L]] <- data.frame(
    modelo = nombre, componente = "AR",
    raiz = sprintf("%.8f %+.8fi", Re(raices$raices_AR), Im(raices$raices_AR)),
    modulo = raices$modulos_AR, stringsAsFactors = FALSE
  )
  if (length(raices$raices_MA)) partes[[length(partes) + 1L]] <- data.frame(
    modelo = nombre, componente = "MA",
    raiz = sprintf("%.8f %+.8fi", Re(raices$raices_MA), Im(raices$raices_MA)),
    modulo = raices$modulos_MA, stringsAsFactors = FALSE
  )
  if (length(partes)) escribir_csv(do.call(rbind, partes), paste0("finalista_raices_", sufijo))
}

saveRDS(resultado, file.path(carpeta_salidas, "fase_etapas_0_3.rds"), version = 3)
cat("\n============================================================\n")
cat("ETAPAS 0-3 COMPLETADAS HASTA SELECCION PENDIENTE\n")
cat("============================================================\n")
cat("Cache:", attr(resultado, "cache_estado"), "\n")
cat("Periodo:", as.character(min(resultado$datos$fechas)), "a",
    as.character(max(resultado$datos$fechas)), "\n")
cat("Lambda Box-Cox conservado:", resultado$boxcox$lambda_usado, "\n")
cat("Diferencia regular fijada: d = 0\n")
cat("Alternativas estacionales evaluadas: D = 0 y D = 1\n")
cat("Candidatos EACF D=0:", nrow(resultado$comparaciones_por_D$D0$tabla), "\n")
cat("Candidatos EACF D=1:", nrow(resultado$comparaciones_por_D$D1$tabla), "\n")
cat("Calendario colombiano: ", nrow(resultado$calendario_colombia), " fechas; ",
    ncol(resultado$xreg_calendario), " regresores construidos.\n", sep = "")
cat("Prueba F exploratoria de indicadores semanales: p = ",
    format.pval(resultado$prueba_dias_semana$valor_p[1], digits = 4), "\n", sep = "")
cat("La matriz de calendario se conserva para la etapa SARIMAX; todavía no se usa en el SARIMA.\n")
cat("Archivos de salida: salidas/ y figs/\n")
cat("Siguiente paso interactivo: source(\"analisis/revisar_modelos.R\")\n")
