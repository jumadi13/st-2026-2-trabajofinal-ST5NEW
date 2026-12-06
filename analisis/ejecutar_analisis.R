# -----------------------------------------------------------------------------
# Ejecutar el flujo secuencial de analisis.
# La primera ejecucion llega hasta los dos finalistas; la segunda finaliza
# usando la decision explicita guardada en config/decisiones_analisis.R.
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
if (!length(archivos_R)) stop("No se encontraron funciones en R/.")
for (f in archivos_R) sys.source(f, envir = .GlobalEnv)

archivo_config <- file.path(raiz, "config", "decisiones_analisis.R")
if (!file.exists(archivo_config)) {
  stop("No existe config/decisiones_analisis.R. Restaure el archivo de decisiones.",
       call. = FALSE)
}
config_env <- new.env(parent = .GlobalEnv)
sys.source(archivo_config, envir = config_env)
if (!exists("decisiones_analisis", envir = config_env, inherits = FALSE)) {
  stop("El archivo de configuracion debe definir 'decisiones_analisis'.",
       call. = FALSE)
}
decisiones_analisis <- config_env$decisiones_analisis

archivo_datos <- file.path(raiz, "datos", "incidentes_viales_motos.xlsx")
forzar <- "--forzar" %in% commandArgs(trailingOnly = TRUE)
resultado <- ejecutar_analisis(
  archivo = archivo_datos,
  fecha_corte = NULL,
  fecha_intervencion = as.Date("2020-03-21"),
  frecuencia = 7,
  decisiones = decisiones_analisis,
  forzar = forzar
)

dir.create(file.path(raiz, "salidas"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(raiz, "figs"), showWarnings = FALSE, recursive = TRUE)
guardar_figuras_analisis(resultado, carpeta = file.path(raiz, "figs"))

escribir_csv <- function(objeto, nombre) {
  if (is.null(objeto)) return(invisible(NULL))
  utils::write.csv(objeto,
    file.path(raiz, "salidas", paste0(nombre, ".csv")),
    row.names = FALSE, fileEncoding = "UTF-8"
  )
}

# Salidas de la fase de identificacion/seleccion, disponibles antes de elegir
# el modelo definitivo.
escribir_csv(resultado$datos$resumen, "resumen_datos")
escribir_csv(resultado$boxcox$tabla, "boxcox")
escribir_csv(resultado$integracion_pre$regular, "integracion_inicial_regular")
escribir_csv(resultado$integracion_pre$estacional, "integracion_inicial_estacional")
escribir_csv(resultado$integracion$regular, "integracion_final_regular")
escribir_csv(resultado$integracion$estacional, "integracion_final_estacional")
escribir_csv(resultado$integracion$hegy, "hegy_final")
escribir_csv(resultado$integracion$acf_pacf_final, "acf_pacf_integracion_final")
escribir_csv(resultado$candidatos_pre$pares_eacf, "pares_eacf_provisionales")
escribir_csv(resultado$candidatos_pre$diagnostico_triangulos, "triangulos_eacf_provisionales")
escribir_csv(resultado$candidatos_pre$candidatos, "candidatos_provisionales")
escribir_csv(resultado$comparacion_pre_sin_constante$tabla, "comparacion_provisional_sin_constante")
escribir_csv(resultado$comparacion_pre$tabla, "comparacion_modelos_provisionales")
escribir_csv(resultado$intervencion$tabla, "intervencion")
escribir_csv(resultado$atipicos_preliminares$tabla, "atipicos_preliminares")
escribir_csv(resultado$candidatos$pares_eacf, "pares_eacf_finales")
escribir_csv(resultado$candidatos$diagnostico_triangulos, "triangulos_eacf_finales")
escribir_csv(resultado$candidatos$tabla_estacional, "firma_estacional_eacf")
escribir_csv(resultado$candidatos$candidatos, "candidatos_eacf")
escribir_csv(resultado$comparacion_modelos$tabla, "comparacion_modelos")
escribir_csv(resultado$comparacion_modelos$finalistas, "finalistas_modelos")
escribir_csv(resultado$resumen_finalistas, "diagnostico_finalistas")
escribir_csv(data.frame(
  etapa = c("Provisional", "Final"),
  incluir_constante_deriva = c(resultado$decision_constante_pre$incluir,
                               resultado$decision_constante_final$incluir),
  metodo = c(resultado$decision_constante_pre$metodo,
             resultado$decision_constante_final$metodo),
  estadistico = c(resultado$decision_constante_pre$estadistico,
                  resultado$decision_constante_final$estadistico),
  error_estandar = c(resultado$decision_constante_pre$error_estandar,
                     resultado$decision_constante_final$error_estandar),
  h = c(resultado$decision_constante_pre$h,
        resultado$decision_constante_final$h),
  explicacion = c(resultado$decision_constante_pre$explicacion,
                  resultado$decision_constante_final$explicacion),
  stringsAsFactors = FALSE
), "decision_constante")

# Exportar el detalle de los cuatro bloques de diagnostico para cada finalista.
for (nombre in names(resultado$diagnosticos_finalistas)) {
  dg <- resultado$diagnosticos_finalistas[[nombre]]
  sufijo <- gsub("[^A-Za-z0-9_-]", "_", nombre)
  agregar_modelo <- function(tabla) {
    if (is.null(tabla) || !nrow(tabla)) return(NULL)
    data.frame(modelo = rep(nombre, nrow(tabla)), tabla,
               check.names = FALSE, stringsAsFactors = FALSE)
  }
  escribir_csv(agregar_modelo(dg$parametros), paste0("finalista_parametros_", sufijo))
  escribir_csv(agregar_modelo(dg$acf_residuos), paste0("finalista_acf_", sufijo))
  escribir_csv(agregar_modelo(dg$ljung_box), paste0("finalista_ljung_box_", sufijo))
  escribir_csv(agregar_modelo(dg$normalidad), paste0("finalista_normalidad_", sufijo))
  escribir_csv(agregar_modelo(dg$resumen), paste0("finalista_resumen_", sufijo))
  raices_dg <- dg$raices
  partes_dg <- list()
  if (length(raices_dg$raices_AR)) {
    partes_dg[[length(partes_dg) + 1L]] <- data.frame(
      componente = "AR", raiz = sprintf("%.8f %+.8fi", Re(raices_dg$raices_AR),
                                          Im(raices_dg$raices_AR)),
      modulo = raices_dg$modulos_AR, stringsAsFactors = FALSE
    )
  }
  if (length(raices_dg$raices_MA)) {
    partes_dg[[length(partes_dg) + 1L]] <- data.frame(
      componente = "MA", raiz = sprintf("%.8f %+.8fi", Re(raices_dg$raices_MA),
                                          Im(raices_dg$raices_MA)),
      modulo = raices_dg$modulos_MA, stringsAsFactors = FALSE
    )
  }
  if (length(partes_dg)) {
    escribir_csv(agregar_modelo(do.call(rbind, partes_dg)),
                 paste0("finalista_raices_", sufijo))
  }
}

cat("\nEstado del flujo:", resultado$estado, "\n")
cat("Cache:", attr(resultado, "cache_estado"), "\n")
cat("Periodo:", as.character(min(resultado$datos$fechas)), "a",
    as.character(max(resultado$datos$fechas)), "\n")
cat("Lambda Box-Cox:", resultado$boxcox$lambda_usado, "\n")
cat("Integracion inicial: d =", resultado$d_pre, "; D =", resultado$D_pre, "\n")
cat("Modelo provisional por BIC:", resultado$nombre_modelo_provisional, "\n")
cat("Orden provisional:", paste(resultado$orden_provisional, collapse = ", "), "\n")
cat("Integracion final: d =", resultado$d, "; D =", resultado$D, "\n")
cat("Candidatos SARIMA filtrados por EACF:",
    resultado$comparacion_modelos$protocolo$numero_candidatos, "\n")
cat("Constante/deriva provisional:", resultado$decision_constante_pre$incluir,
    "(", resultado$decision_constante_pre$metodo, ")\n")
cat("Constante/deriva final:", resultado$decision_constante_final$incluir,
    "(", resultado$decision_constante_final$metodo, ")\n")

if (identical(resultado$estado, "seleccion_pendiente")) {
  cat("\nSE REQUIERE UNA DECISION DEL ANALISTA.\n")
  cat("Revise salidas/diagnostico_finalistas.csv y los archivos finalista_*.csv.\n")
  cat("Modelos disponibles:\n")
  for (nombre in resultado$comparacion_modelos$finalistas$modelo) {
    cat(" - ", nombre, "\n", sep = "")
  }
  cat("\nCopie el nombre elegido en modelo_final dentro de ")
  cat("config/decisiones_analisis.R y vuelva a ejecutar el script.\n")
  cat("La fase intermedia queda guardada; no se repetiran EACF ni estimaciones CSS/ML.\n")
} else {
  escribir_csv(resultado$tabla_parametros, "parametros_modelo")
  escribir_csv(resultado$ljung_box, "ljung_box")
  escribir_csv(resultado$normalidad, "normalidad_residuos")
  escribir_csv(resultado$diagnostico_final$resumen, "diagnostico_modelo_final")
  escribir_csv(resultado$atipicos$tabla, "candidatos_atipicos")
  escribir_csv(resultado$sobreajuste, "sobreajuste")

  raices <- resultado$raices
  partes <- list()
  if (length(raices$modulos_AR)) {
    partes[[length(partes) + 1L]] <- data.frame(
      componente = "AR",
      raiz = sprintf("%.8f %+.8fi", Re(raices$raices_AR), Im(raices$raices_AR)),
      modulo = raices$modulos_AR
    )
  }
  if (length(raices$modulos_MA)) {
    partes[[length(partes) + 1L]] <- data.frame(
      componente = "MA",
      raiz = sprintf("%.8f %+.8fi", Re(raices$raices_MA), Im(raices$raices_MA)),
      modulo = raices$modulos_MA
    )
  }
  tabla_raices <- if (length(partes)) do.call(rbind, partes) else
    data.frame(componente = character(), raiz = character(), modulo = numeric())
  escribir_csv(tabla_raices, "raices")

  writeLines(capture.output(utils::sessionInfo()),
             con = file.path(raiz, "sesion-info.txt"), useBytes = TRUE)
  cat("\nModelo final elegido:", resultado$modelo_final_nombre, "\n")
  cat("Atipicos finales retenidos:", nrow(resultado$atipicos$tabla), "\n")
  cat("Ljung-Box (p-valores):",
      paste(round(resultado$ljung_box$valor_p, 4), collapse = ", "), "\n")
  cat("Normalidad Jarque-Bera (p-valor):", resultado$normalidad$valor_p[1], "\n")
  cat("Analisis final guardado. Figuras: figs/; tablas: salidas/.\n")
}
