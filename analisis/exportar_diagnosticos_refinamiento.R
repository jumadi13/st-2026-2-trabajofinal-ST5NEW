# ============================================================
# PROYECTO: SERIES TEMPORALES
# ETAPA: REFINAMIENTO SARIMAX
#
# OBJETIVO:
# Exportar los diagnosticos residuales de los dos modelos d=1,D=0
# usando exclusivamente los ajustes y diagnosticos almacenados.
#
# CORRECCIONES:
# - La alineacion residuo/ajustado se hace por indice temporal y fecha.
# - No se utiliza tail() para igualar longitudes.
# - Se comprueba que los residuos alineados coincidan con los guardados.
# - Se exportan las raices AR y MA en una tabla explicita.
# - El grafico temporal utiliza fechas reales, no solo numeros de observacion.
#
# No reestima modelos ni ejecuta deteccion de atipicos.
# ============================================================


# ------------------------------------------------------------
# 1. IDENTIFICAR LA RAIZ DEL PROYECTO
# ------------------------------------------------------------

argumentos <- commandArgs(trailingOnly = FALSE)
archivo_script <- sub("^--file=", "", argumentos[grepl("^--file=", argumentos)])

if (length(archivo_script) == 1L && nzchar(archivo_script)) {
  raiz <- normalizePath(file.path(dirname(archivo_script), ".."),
                        winslash = "/", mustWork = TRUE)
} else if (file.exists(file.path(getwd(), "README.md")) &&
           dir.exists(file.path(getwd(), "R"))) {
  raiz <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
} else {
  stop("Ejecute este archivo desde la raiz del proyecto o mediante Rscript.",
       call. = FALSE)
}

archivo_rds <- file.path(raiz, "salidas", "refinamiento_sarimax",
                         "refinamiento_sarimax.rds")
archivo_base <- file.path(raiz, "salidas", "fase_etapas_0_3.rds")
directorio_salida <- file.path(raiz, "salidas", "diagnosticos_residuales_d1")

if (!file.exists(archivo_rds)) {
  stop("No se encontro el archivo RDS de refinamiento: ", archivo_rds,
       call. = FALSE)
}
if (!file.exists(archivo_base)) {
  stop("No se encontro la cache de etapas 0-3: ", archivo_base,
       ". Se necesita para recuperar las fechas originales.", call. = FALSE)
}

# La funcion de alineacion y la conversion de raices se encuentran en este
# modulo. No se cargan ni ejecutan los scripts de estimacion.
sys.source(file.path(raiz, "R", "06_diagnostico.R"), envir = environment())

obj <- readRDS(archivo_rds)
base <- readRDS(archivo_base)

if (!identical(obj$estado, "refinamiento_completado")) {
  stop("El archivo RDS no tiene el estado refinamiento_completado.",
       call. = FALSE)
}
if (is.null(base$datos$fechas) || is.null(base$serie_sin_atipicos) ||
    is.null(base$frecuencia)) {
  stop("La cache de etapas 0-3 no contiene fechas, serie y frecuencia.",
       call. = FALSE)
}

fechas <- as.Date(base$datos$fechas)
periodo <- as.integer(base$frecuencia)
serie_referencia <- stats::ts(as.numeric(base$serie_sin_atipicos),
                              frequency = periodo)

if (length(fechas) != length(serie_referencia)) {
  stop("Las fechas no tienen la misma longitud que la serie usada en SARIMAX.",
       call. = FALSE)
}
if (periodo != 7L) {
  stop("Se esperaba frecuencia semanal 7; se encontro: ", periodo,
       call. = FALSE)
}


# ------------------------------------------------------------
# 2. IDENTIFICAR LOS DOS MODELOS FINALISTAS
# ------------------------------------------------------------

modelos <- list(
  SARIMAX_1_1_1_0_0_1 =
    obj$resultados[["d1_SARIMAX.1.0.1..0.0.1..7."]],
  SARIMAX_1_1_1_1_0_0 =
    obj$resultados[["d1_SARIMAX.1.0.1..1.0.0..7."]]
)

if (any(vapply(modelos, is.null, logical(1)))) {
  stop("No se encontraron los dos finalistas dentro del RDS de refinamiento.",
       call. = FALSE)
}

for (nombre in names(modelos)) {
  z <- modelos[[nombre]]
  if (!identical(as.integer(z$d), 1L) || !identical(as.integer(z$D), 0L)) {
    stop("El objeto ", nombre, " no corresponde a d=1,D=0.", call. = FALSE)
  }
  if (is.null(z$ajuste_final$ajuste) || is.null(z$ajuste_final$diagnostico)) {
    stop("Falta el ajuste o el diagnostico final del modelo ", nombre,
         call. = FALSE)
  }
}


dir.create(directorio_salida, recursive = TRUE, showWarnings = FALSE)


# ------------------------------------------------------------
# 3. FUNCIONES DE EXPORTACION
# ------------------------------------------------------------

exportar_tabla <- function(tabla, nombre_archivo) {
  if (is.data.frame(tabla)) {
    utils::write.csv(
      tabla,
      file = file.path(directorio_salida, nombre_archivo),
      row.names = FALSE,
      na = "",
      fileEncoding = "UTF-8"
    )
  } else {
    message("No se exporto ", nombre_archivo,
            ": el objeto no es un data.frame.")
  }
}

exportar_pdf_diagnosticos <- function(alineados, nombre, archivo_pdf) {
  residuos <- alineados$residuo
  valores_ajustados <- alineados$valor_ajustado

  grDevices::pdf(file = archivo_pdf, width = 11, height = 8.5,
                 onefile = TRUE)
  tryCatch({
    # PAGINA 1: RESIDUOS CONTRA FECHAS REALES
    graphics::par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
    graphics::plot(
      alineados$fecha, residuos, type = "l",
      main = paste("Residuos en el tiempo -", nombre),
      xlab = "Fecha", ylab = "Residuo", xaxt = "n"
    )
    marcas <- seq.Date(
      from = as.Date(format(min(alineados$fecha), "%Y-%m-01")),
      to = max(alineados$fecha), by = "6 months"
    )
    graphics::axis.Date(1, at = marcas, format = "%Y-%m", las = 2, cex.axis = 0.8)
    graphics::abline(h = 0, lty = 2)

    # PAGINA 2: ACF
    stats::acf(residuos, lag.max = 56,
               main = paste("ACF de residuos -", nombre))

    # PAGINA 3: PACF
    stats::pacf(residuos, lag.max = 56,
                main = paste("PACF de residuos -", nombre))

    # PAGINA 4: HISTOGRAMA
    graphics::hist(
      residuos, breaks = "FD", probability = TRUE,
      main = paste("Histograma de residuos -", nombre),
      xlab = "Residuos"
    )
    if (stats::sd(residuos) > 0) {
      graphics::curve(
        stats::dnorm(x, mean = mean(residuos), sd = stats::sd(residuos)),
        add = TRUE, lwd = 2
      )
    }

    # PAGINA 5: Q-Q
    stats::qqnorm(residuos, main = paste("Grafico Q-Q -", nombre))
    stats::qqline(residuos, col = "red", lwd = 2)

    # PAGINA 6: RESIDUOS CONTRA AJUSTADOS, YA ALINEADOS POR FECHA
    graphics::plot(
      valores_ajustados, residuos,
      main = paste("Residuos vs valores ajustados -", nombre),
      xlab = "Valores ajustados", ylab = "Residuos"
    )
    graphics::abline(h = 0, lty = 2)
  }, finally = {
    grDevices::dev.off()
  })
}


# ------------------------------------------------------------
# 4. EXPORTAR TABLAS Y GRAFICOS DE CADA MODELO
# ------------------------------------------------------------

resumen_alineacion <- vector("list", length(modelos))
nombres_modelos <- names(modelos)

for (i in seq_along(modelos)) {
  nombre <- nombres_modelos[i]
  message("\nProcesando sin reestimar: ", nombre)

  resultado <- modelos[[nombre]]
  ajuste_final <- resultado$ajuste_final
  ajuste <- ajuste_final$ajuste
  diagnostico <- ajuste_final$diagnostico

  # Esta funcion reproduce la misma seleccion de residuos que
  # residuos_diagnostico(): elimina primero d+sD posiciones iniciales y luego
  # filtra valores no finitos. Despues mapea esos residuos y los ajustados a
  # las fechas originales y verifica que coincidan con el diagnostico guardado.
  alineados <- alinear_residuos_ajustados(
    modelo = ajuste,
    serie_referencia = serie_referencia,
    fechas = fechas,
    residuos_diagnostico = diagnostico$residuos
  )

  if (nrow(alineados) != length(diagnostico$residuos)) {
    stop("El numero de pares fecha-residuo-ajustado no coincide con el ",
         "diagnostico guardado para ", nombre, call. = FALSE)
  }

  # Tablas previamente disponibles.
  exportar_tabla(diagnostico$resumen, paste0(nombre, "_resumen.csv"))
  exportar_tabla(diagnostico$parametros, paste0(nombre, "_parametros.csv"))
  exportar_tabla(diagnostico$parametros_dinamicos,
                 paste0(nombre, "_parametros_dinamicos.csv"))
  exportar_tabla(diagnostico$parametros_exogenos,
                 paste0(nombre, "_parametros_exogenos.csv"))
  exportar_tabla(diagnostico$acf_residuos,
                 paste0(nombre, "_acf_residuos.csv"))
  exportar_tabla(diagnostico$ljung_box,
                 paste0(nombre, "_ljung_box.csv"))
  exportar_tabla(diagnostico$normalidad,
                 paste0(nombre, "_normalidad.csv"))
  exportar_tabla(resultado$historial,
                 paste0(nombre, "_historial_exogenas.csv"))

  # Correccion: exportar explicitamente los valores de las raices.
  tabla_raices <- tabla_raices_diagnostico(diagnostico$raices)
  exportar_tabla(tabla_raices, paste0(nombre, "_raices.csv"))

  # Evidencia auditable de la alineacion temporal.
  exportar_tabla(alineados, paste0(nombre, "_residuos_ajustados_fecha.csv"))
  resumen_alineacion[[i]] <- data.frame(
    modelo = nombre,
    n_serie_original = length(serie_referencia),
    n_residuos_diagnostico = length(diagnostico$residuos),
    n_pares_alineados = nrow(alineados),
    fecha_inicial = as.character(min(alineados$fecha)),
    fecha_final = as.character(max(alineados$fecha)),
    indices_consecutivos = all(diff(alineados$indice) == 1L),
    residuos_coinciden_con_diagnostico = TRUE,
    stringsAsFactors = FALSE
  )

  saveRDS(
    diagnostico,
    file = file.path(directorio_salida,
                     paste0(nombre, "_diagnostico_completo.rds"))
  )

  archivo_pdf <- file.path(directorio_salida,
                           paste0(nombre, "_diagnosticos.pdf"))
  exportar_pdf_diagnosticos(alineados, resultado$modelo, archivo_pdf)

  informacion_modelo <- list(
    modelo = resultado$modelo,
    d = resultado$d,
    D = resultado$D,
    exogenas_finales = resultado$exogenas_finales,
    deterministas_finales = resultado$deterministas_finales,
    decision_deriva = resultado$decision_deriva,
    numero_serie_original = length(serie_referencia),
    numero_residuos_diagnostico = length(diagnostico$residuos),
    numero_pares_alineados = nrow(alineados),
    fecha_inicial_diagnostico = min(alineados$fecha),
    fecha_final_diagnostico = max(alineados$fecha),
    alineacion_temporal_verificada = TRUE,
    metodo_alineacion = paste0(
      "Indices temporales del modelo; misma exclusion inicial d+sD que ",
      "residuos_diagnostico(); sin tail()"
    )
  )
  saveRDS(
    informacion_modelo,
    file = file.path(directorio_salida,
                     paste0(nombre, "_informacion.rds"))
  )

  message("Finalizado: ", resultado$modelo,
          " | n alineado = ", nrow(alineados),
          " | fechas = ", min(alineados$fecha), " a ", max(alineados$fecha))
}

exportar_tabla(do.call(rbind, resumen_alineacion),
               "verificacion_alineacion_temporal.csv")


# ------------------------------------------------------------
# 5. COMPARACION DE LOS DOS MODELOS d=1,D=0
# ------------------------------------------------------------

resumen_d1 <- obj$resumen[obj$resumen$d == 1 & obj$resumen$D == 0, , drop = FALSE]
resumen_d1 <- resumen_d1[resumen_d1$modelo %in% c(
  "SARIMAX(1,1,1)(0,0,1)[7]",
  "SARIMAX(1,1,1)(1,0,0)[7]"
), , drop = FALSE]

if (nrow(resumen_d1) != 2L) {
  stop("La tabla resumen no contiene exactamente los dos finalistas d=1,D=0.",
       call. = FALSE)
}
resumen_d1$delta_AIC <- resumen_d1$AIC_ML - min(resumen_d1$AIC_ML)
resumen_d1$delta_BIC <- resumen_d1$BIC_ML - min(resumen_d1$BIC_ML)
exportar_tabla(resumen_d1, "comparacion_modelos_d1.csv")

# Comparacion directa de las estructuras residuales y parametros dinamicos.
dg_sma <- modelos$SARIMAX_1_1_1_0_0_1$ajuste_final$diagnostico
dg_sar <- modelos$SARIMAX_1_1_1_1_0_0$ajuste_final$diagnostico

acf_sma <- dg_sma$acf_residuos
acf_sar <- dg_sar$acf_residuos
names(acf_sma)[-1L] <- paste0(names(acf_sma)[-1L], "_SMA")
names(acf_sar)[-1L] <- paste0(names(acf_sar)[-1L], "_SAR")
comparacion_acf <- merge(acf_sma, acf_sar, by = "rezago", all = TRUE,
                         sort = TRUE)
exportar_tabla(comparacion_acf, "comparacion_acf_pacf_d1.csv")

param_sma <- dg_sma$parametros_dinamicos
param_sma$modelo <- "SARIMAX(1,1,1)(0,0,1)[7]"
param_sar <- dg_sar$parametros_dinamicos
param_sar$modelo <- "SARIMAX(1,1,1)(1,0,0)[7]"
comparacion_parametros <- rbind(param_sma, param_sar)
exportar_tabla(comparacion_parametros,
               "comparacion_parametros_dinamicos_d1.csv")

raices_sma <- tabla_raices_diagnostico(dg_sma$raices)
raices_sma$modelo <- "SARIMAX(1,1,1)(0,0,1)[7]"
raices_sar <- tabla_raices_diagnostico(dg_sar$raices)
raices_sar$modelo <- "SARIMAX(1,1,1)(1,0,0)[7]"
comparacion_raices <- rbind(raices_sma, raices_sar)
exportar_tabla(comparacion_raices, "comparacion_raices_d1.csv")


# ------------------------------------------------------------
# 6. FINALIZACION
# ------------------------------------------------------------

message("\n================================================")
message("DIAGNOSTICOS EXPORTADOS CON ALINEACION VERIFICADA")
message("================================================")
message("Directorio: ", normalizePath(directorio_salida, winslash = "/"))
message("No se reestimaron modelos ni se ejecutaron detecciones de atipicos.")
