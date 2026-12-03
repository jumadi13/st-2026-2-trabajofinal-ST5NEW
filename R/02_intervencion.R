# -----------------------------------------------------------------------------
# 02_intervencion.R
# Comparacion de intervencion nula, escalon y pulso con decaimiento.
# -----------------------------------------------------------------------------

#' Construir regresores de intervencion
#' @param fechas Fechas de la serie.
#' @param fecha_intervencion Fecha de inicio del evento.
#' @param delta Parametro de decaimiento, entre 0 y 1.
#' @return Matriz con escalon y pulso exponencial.
crear_xreg_intervencion <- function(fechas, fecha_intervencion, delta = 0.99) {
  fechas <- as.Date(fechas)
  fecha_intervencion <- as.Date(fecha_intervencion)
  if (!is.finite(delta) || delta <= 0 || delta >= 1) {
    stop("'delta' debe estar estrictamente entre 0 y 1.", call. = FALSE)
  }
  tiempo_relativo <- as.integer(fechas - fecha_intervencion)
  escalon <- as.numeric(tiempo_relativo >= 0)
  decaimiento <- ifelse(tiempo_relativo >= 0, delta^pmax(tiempo_relativo, 0), 0)
  cbind(escalon = escalon, decaimiento = decaimiento)
}

#' Comparar especificaciones de intervencion manteniendo fija la dinamica ARIMA
#'
#' El orden ARIMA se identifica inicialmente con la muestra anterior al evento.
#' Luego se mantiene fijo para comparar, sobre la misma serie completa, ausencia
#' de intervencion, escalon y decaimiento exponencial.
#'
#' @param serie Serie ya transformada.
#' @param fechas Fechas alineadas con la serie.
#' @param fecha_intervencion Fecha inicial del evento.
#' @param orden_base Orden c(p,d,q,P,D,Q,m). Si es NULL se obtiene con auto.arima.
#' @param intervalo_delta Intervalo donde se optimiza delta.
#' @return Lista con ajuste previo, tabla comparativa, modelo elegido, regresor,
#'   efecto estimado y serie ajustada.
ajustar_intervencion <- function(serie,
                                 fechas,
                                 fecha_intervencion,
                                 orden_base = NULL,
                                 intervalo_delta = c(0.95, 0.999)) {
  if (!requireNamespace("forecast", quietly = TRUE)) {
    stop("Instale el paquete 'forecast'.", call. = FALSE)
  }
  y <- stats::ts(as.numeric(serie), frequency = stats::frequency(serie))
  fechas <- as.Date(fechas)
  fecha_intervencion <- as.Date(fecha_intervencion)
  if (length(y) != length(fechas) || !any(fechas == fecha_intervencion)) {
    stop("La fecha de intervencion debe estar en el calendario de la serie.",
         call. = FALSE)
  }

  modelo_pre <- NULL
  if (is.null(orden_base)) {
    idx_pre <- which(fechas < fecha_intervencion)
    if (length(idx_pre) < 30L) {
      stop("Muestra previa demasiado corta para identificar el modelo base.",
           call. = FALSE)
    }
    y_pre <- stats::ts(as.numeric(y)[idx_pre], frequency = stats::frequency(y))
    modelo_pre <- forecast::auto.arima(
      y_pre, seasonal = TRUE, stepwise = FALSE, approximation = FALSE,
      allowdrift = FALSE, allowmean = FALSE
    )
    orden_base <- as.integer(forecast::arimaorder(modelo_pre))
  } else {
    orden_base <- as.integer(orden_base)
  }
  if (length(orden_base) < 6L) {
    stop("'orden_base' debe contener p,d,q,P,D,Q.", call. = FALSE)
  }

  orden <- orden_base[1:3]
  orden_estacional <- orden_base[4:6]
  s <- stats::frequency(y)

  ajustar <- function(xreg = NULL) {
    forecast::Arima(
      y, order = orden,
      seasonal = list(order = orden_estacional, period = s),
      xreg = xreg, method = "ML", include.constant = FALSE
    )
  }

  modelo_nulo <- ajustar(NULL)
  x_escalon <- crear_xreg_intervencion(fechas, fecha_intervencion)[, "escalon", drop = FALSE]
  modelo_escalon <- ajustar(x_escalon)

  objetivo_delta <- function(delta) {
    xr <- crear_xreg_intervencion(fechas, fecha_intervencion, delta)[,
                                  "decaimiento", drop = FALSE]
    tryCatch(ajustar(xr)$aicc, error = function(e) Inf)
  }
  optimo <- stats::optimize(objetivo_delta, interval = intervalo_delta)
  delta_optimo <- optimo$minimum
  x_decaimiento <- crear_xreg_intervencion(
    fechas, fecha_intervencion, delta_optimo
  )[, "decaimiento", drop = FALSE]
  modelo_decaimiento <- ajustar(x_decaimiento)

  tabla <- data.frame(
    intervencion = c("Ninguna", "Escalon", "Pulso con decaimiento"),
    delta = c(NA_real_, NA_real_, delta_optimo),
    AICc = c(modelo_nulo$aicc, modelo_escalon$aicc, modelo_decaimiento$aicc)
  )
  tabla <- tabla[order(tabla$AICc), , drop = FALSE]
  mejor_nombre <- tabla$intervencion[1]

  if (mejor_nombre == "Ninguna") {
    modelo_elegido <- modelo_nulo
    xreg_elegido <- NULL
    efecto <- rep(0, length(y))
    beta <- NA_real_
    error_estandar <- NA_real_
  } else if (mejor_nombre == "Escalon") {
    modelo_elegido <- modelo_escalon
    xreg_elegido <- x_escalon
    beta <- unname(stats::coef(modelo_elegido)["escalon"])
    error_estandar <- sqrt(diag(stats::vcov(modelo_elegido)))["escalon"]
    efecto <- as.numeric(xreg_elegido[, 1]) * beta
  } else {
    modelo_elegido <- modelo_decaimiento
    xreg_elegido <- x_decaimiento
    beta <- unname(stats::coef(modelo_elegido)["decaimiento"])
    error_estandar <- sqrt(diag(stats::vcov(modelo_elegido)))["decaimiento"]
    efecto <- as.numeric(xreg_elegido[, 1]) * beta
  }

  serie_ajustada <- stats::ts(as.numeric(y) - efecto, frequency = s)
  list(
    modelo_pre = modelo_pre,
    orden_base = orden_base,
    tabla = tabla,
    modelos = list(nulo = modelo_nulo, escalon = modelo_escalon,
                   decaimiento = modelo_decaimiento),
    tipo_elegido = mejor_nombre,
    modelo = modelo_elegido,
    xreg = xreg_elegido,
    delta = if (mejor_nombre == "Pulso con decaimiento") delta_optimo else NA_real_,
    beta = as.numeric(beta),
    error_estandar = as.numeric(error_estandar),
    efecto = efecto,
    serie_ajustada = serie_ajustada,
    fechas = fechas,
    fecha_intervencion = fecha_intervencion
  )
}
