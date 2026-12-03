# -----------------------------------------------------------------------------
# 07_flujo_analisis.R
# Orquestacion del analisis de la serie hasta el diagnostico.
# -----------------------------------------------------------------------------

#' Calcular el flujo de analisis hasta el diagnostico (sin cache)
#'
#' @param archivo Ruta del archivo original.
#' @param fecha_corte Fecha maxima incluida o NULL.
#' @param fecha_intervencion Fecha inicial de la intervencion.
#' @param frecuencia Periodo estacional diario (7).
#' @return Lista con datos, transformacion, intervencion, integracion,
#'   identificacion, candidatos y diagnosticos.
calcular_analisis <- function(archivo,
                        fecha_corte = NULL,
                        fecha_intervencion = as.Date("2020-03-21"),
                        frecuencia = 7) {
  datos <- leer_serie(archivo, fecha_corte = fecha_corte,
                      frecuencia = frecuencia)

  boxcox <- perfil_lambda(
    datos$serie, datos$fechas,
    fecha_intervencion = fecha_intervencion
  )
  serie_bc <- boxcox_tr(datos$serie, boxcox$lambda_usado)

  intervencion <- ajustar_intervencion(
    serie = serie_bc,
    fechas = datos$fechas,
    fecha_intervencion = fecha_intervencion
  )
  serie_ajustada <- intervencion$serie_ajustada

  integracion <- evaluar_integracion(serie_ajustada)
  d <- integracion$d_sugerido
  D <- integracion$D_sugerido
  if (d > 2L || D > 1L) {
    stop("La seleccion automatica de diferencias excede el rango contemplado.",
         call. = FALSE)
  }
  serie_estacionaria <- aplicar_diferencias(
    serie_ajustada, d = d, D = D, periodo = frecuencia
  )
  pruebas_nivel <- prueba_raiz_unitaria(serie_ajustada)
  pruebas_diferenciada <- prueba_raiz_unitaria(serie_estacionaria)

  identificacion <- identificar_serie(
    serie_estacionaria, lag_max = 4 * frecuencia,
    ar_max = 6, ma_max = 6
  )

  comparacion <- comparar_modelos(
    serie = serie_bc, d = d, D = D, periodo = frecuencia,
    xreg = intervencion$xreg,
    p_vals = 0:3, q_vals = 0:3, P_vals = 0:2, Q_vals = 0:1
  )
  modelo_final <- comparacion$mejor_modelo
  coeficientes <- stats::coef(modelo_final)
  matriz_vcov <- tryCatch(stats::vcov(modelo_final), error = function(e) NULL)
  if (is.null(matriz_vcov)) {
    errores_estandar <- rep(NA_real_, length(coeficientes))
  } else {
    varianzas <- diag(matriz_vcov)
    errores_estandar <- ifelse(varianzas >= 0, sqrt(varianzas), NA_real_)
    errores_estandar[!is.finite(errores_estandar)] <- NA_real_
  }
  tabla_parametros <- data.frame(
    parametro = names(coeficientes),
    estimacion = as.numeric(coeficientes),
    error_estandar = as.numeric(errores_estandar),
    stringsAsFactors = FALSE
  )
  tabla_parametros$estadistico <- tabla_parametros$estimacion /
    tabla_parametros$error_estandar
  tabla_parametros$valor_p_aprox <- 2 * stats::pnorm(-abs(tabla_parametros$estadistico))

  raices <- raices_modelo(modelo_final)
  ljung <- ljung_box(modelo_final, rezagos = c(2 * frecuencia, 4 * frecuencia))
  atipicos <- detectar_atipicos(
    modelo_final, fechas = datos$fechas,
    periodo = frecuencia, delta = 0.7, umbral = 3.5
  )
  sobre <- sobreajuste(modelo_final, serie_bc, xreg = intervencion$xreg)

  list(
    datos = datos,
    boxcox = boxcox,
    serie_boxcox = serie_bc,
    intervencion = intervencion,
    serie_ajustada = serie_ajustada,
    integracion = integracion,
    d = d, D = D,
    serie_estacionaria = serie_estacionaria,
    pruebas_nivel = pruebas_nivel,
    pruebas_diferenciada = pruebas_diferenciada,
    identificacion = identificacion,
    comparacion_modelos = comparacion,
    modelo_final = modelo_final,
    tabla_parametros = tabla_parametros,
    raices = raices,
    ljung_box = ljung,
    atipicos = atipicos,
    sobreajuste = sobre
  )
}

#' Guardar figuras resumen del analisis
#' @param resultado Salida de ejecutar_analisis().
#' @param carpeta Directorio destino.
guardar_figuras_analisis <- function(resultado, carpeta = "figs") {
  if (!dir.exists(carpeta)) dir.create(carpeta, recursive = TRUE)
  datos <- resultado$datos
  grDevices::png(file.path(carpeta, "01-serie-original.png"),
                 width = 1500, height = 650, res = 150)
  graphics::plot(datos$fechas, datos$conteos, type = "l",
                 xlab = "Fecha", ylab = "Incidentes diarios",
                 main = "Conteo diario de incidentes viales de motocicleta")
  graphics::abline(v = resultado$intervencion$fecha_intervencion,
                   lty = 2, col = "red")
  grDevices::dev.off()

  grDevices::png(file.path(carpeta, "02-serie-ajustada.png"),
                 width = 1500, height = 650, res = 150)
  graphics::plot(datos$fechas, resultado$serie_boxcox, type = "l",
                 col = "grey55", xlab = "Fecha",
                 ylab = "Escala transformada",
                 main = "Serie transformada y ajustada por intervencion")
  graphics::lines(datos$fechas, resultado$serie_ajustada, col = "blue")
  graphics::legend("topleft", legend = c("Box-Cox", "Ajustada"),
                   col = c("grey55", "blue"), lty = 1, bty = "n")
  grDevices::dev.off()

  grDevices::png(file.path(carpeta, "03-acf-pacf.png"),
                 width = 1500, height = 700, res = 150)
  graficar_acf_pacf(resultado$serie_estacionaria,
                    lag_max = 4 * datos$frecuencia,
                    titulo = "Serie diferenciada")
  grDevices::dev.off()

  grDevices::png(file.path(carpeta, "04-residuos.png"),
                 width = 1500, height = 700, res = 150)
  e <- stats::na.omit(stats::residuals(resultado$modelo_final))
  op <- graphics::par(mfrow = c(2, 2))
  graphics::plot(e, type = "l", main = "Residuos", xlab = "Tiempo", ylab = "Residuo")
  graphics::abline(h = 0, lty = 2)
  forecast::Acf(e, main = "ACF de residuos", lag.max = 4 * datos$frecuencia)
  stats::qqnorm(e, main = "Grafico Q-Q de residuos")
  stats::qqline(e, col = "red")
  graphics::hist(e, breaks = "FD", main = "Distribucion de residuos", xlab = "Residuo")
  graphics::par(op)
  grDevices::dev.off()

  invisible(carpeta)
}
