# -----------------------------------------------------------------------------
# 02_intervencion.R
# Modelos de intervencion: respuestas abruptas y graduales.
# -----------------------------------------------------------------------------

#' Construir las cuatro formas de respuesta de una intervencion conocida
#'
#' @param fechas Fechas de la serie.
#' @param fecha_intervencion Fecha en que ocurre el evento.
#' @param delta Parametro de propagacion, estrictamente entre 0 y 1.
#' @param retardo Numero de periodos entre el evento y el inicio de la respuesta.
#' @return Matriz con escalon, pulso, respuesta gradual permanente y temporal.
crear_xreg_intervencion <- function(fechas, fecha_intervencion,
                                    delta = 0.7, retardo = 0L) {
  fechas <- as.Date(fechas)
  fecha_intervencion <- as.Date(fecha_intervencion)
  if (length(delta) != 1L || !is.finite(delta) || delta <= 0 || delta >= 1) {
    stop("'delta' debe estar estrictamente entre 0 y 1.", call. = FALSE)
  }
  if (length(retardo) != 1L || is.na(retardo) || retardo < 0 ||
      retardo != as.integer(retardo)) {
    stop("'retardo' debe ser un entero no negativo.", call. = FALSE)
  }

  k <- as.integer(fechas - fecha_intervencion) - as.integer(retardo)
  escalon <- as.numeric(k >= 0)
  pulso <- as.numeric(k == 0)
  gradual_permanente <- numeric(length(k))
  gradual_temporal <- numeric(length(k))
  activos <- which(k >= 0)
  if (length(activos)) {
    gradual_permanente[activos] <-
      (1 - delta^(k[activos] + 1)) / (1 - delta)
    gradual_temporal[activos] <- delta^k[activos]
  }

  cbind(
    abrupta_permanente = escalon,
    abrupta_temporal = pulso,
    gradual_permanente = gradual_permanente,
    gradual_temporal = gradual_temporal
  )
}

#' Calcular AICc incorporando parametros no incluidos en el ajuste ARIMA
#'
#' El parametro delta se estima por perfil y debe contarse como un parametro
#' adicional al comparar las respuestas graduales.
#'
#' @param modelo Modelo ARIMA estimado por maxima verosimilitud.
#' @param parametros_adicionales Numero de parametros estimados fuera del ARIMA.
#' @return Valor AICc corregido.
aicc_intervencion <- function(modelo, parametros_adicionales = 0L) {
  ll <- stats::logLik(modelo)
  n <- attr(ll, "nobs")
  if (is.null(n)) n <- sum(is.finite(stats::residuals(modelo)))
  k <- attr(ll, "df") + parametros_adicionales
  if (!is.finite(n) || !is.finite(k) || n <= k + 1) return(Inf)
  -2 * as.numeric(ll) + 2 * k + 2 * k * (k + 1) / (n - k - 1)
}

#' Comparar respuestas de intervencion con ruido SARIMA comun
#'
#' El orden del ruido se identifica con la muestra previa al evento, despues
#' de aplicar los ordenes d y D determinados en la etapa de integracion. Luego
#' las cinco especificaciones se estiman por ML sobre la muestra completa.
#'
#' @param serie Serie transformada en niveles.
#' @param fechas Fechas alineadas con la serie.
#' @param fecha_intervencion Fecha de inicio del evento.
#' @param orden_base Orden provisional c(p,d,q,P,D,Q), identificado con EACF.
#' @param orden_diferencias Argumento heredado; el orden completo debe venir en orden_base.
#' @param intervalo_delta Rango para perfilar delta en las respuestas graduales.
#' @param retardo Retardo postulado entre evento y respuesta.
#' @param seleccion_manual Nombre de una alternativa de la tabla; NULL usa AICc.
#' @param xreg_base Regresores deterministas que permanecen en todas las alternativas.
#' @return Lista con modelos comparados, respuesta seleccionada y efecto estimado.
ajustar_intervencion <- function(serie, fechas, fecha_intervencion,
                                 orden_base = NULL,
                                 orden_diferencias = c(0L, 0L),
                                 intervalo_delta = c(0.01, 0.99),
                                 retardo = 0L, seleccion_manual = NULL, xreg_base = NULL) {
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
  if (length(intervalo_delta) != 2L || intervalo_delta[1] <= 0 ||
      intervalo_delta[2] >= 1 || intervalo_delta[1] >= intervalo_delta[2]) {
    stop("'intervalo_delta' debe estar contenido en (0, 1).", call. = FALSE)
  }

  if (is.null(orden_base)) {
    stop(paste0(
      "'orden_base' es obligatorio. Primero identifique el ruido con ACF/PACF/EACF; ",
      "esta funcion no debe volver a seleccionar modelos por su cuenta."
    ), call. = FALSE)
  }
  orden_base_num <- suppressWarnings(as.numeric(orden_base))
  if (length(orden_base_num) != 6L || any(!is.finite(orden_base_num)) ||
      any(orden_base_num < 0) || any(orden_base_num != round(orden_base_num))) {
    stop("'orden_base' debe contener seis enteros no negativos: p,d,q,P,D,Q.",
         call. = FALSE)
  }
  orden_base <- as.integer(orden_base_num)
  orden <- orden_base[c(1, 2, 3)]
  orden_estacional <- orden_base[c(4, 5, 6)]
  s <- stats::frequency(y)
  if (!is.null(xreg_base)) {
    xreg_base <- as.matrix(xreg_base)
    storage.mode(xreg_base) <- "double"
    if (nrow(xreg_base) != length(y) || any(!is.finite(xreg_base))) {
      stop("'xreg_base' debe tener una fila finita por observacion.", call. = FALSE)
    }
    if (is.null(colnames(xreg_base))) {
      colnames(xreg_base) <- paste0("xreg_base_", seq_len(ncol(xreg_base)))
    }
  }
  ajustar <- function(xreg_evento = NULL) {
    xreg_total <- combinar_xreg(xreg_base, xreg_evento)
    forecast::Arima(
      y, order = orden,
      seasonal = list(order = orden_estacional, period = s),
      xreg = xreg_total, method = "ML", include.constant = FALSE
    )
  }

  modelo_nulo <- ajustar(NULL)
  aicc_nulo <- aicc_intervencion(modelo_nulo)
  formas <- c("Abrupta permanente", "Abrupta temporal",
              "Gradual permanente", "Gradual temporal")
  columnas <- c("abrupta_permanente", "abrupta_temporal",
                "gradual_permanente", "gradual_temporal")
  delta_optimo <- setNames(rep(NA_real_, length(formas)), formas)
  modelos <- list(Ninguna = modelo_nulo)
  regresores <- list(Ninguna = xreg_base)
  regresores_evento <- list(Ninguna = NULL)
  aicc <- c(Ninguna = aicc_nulo)

  for (i in seq_along(formas)) {
    nombre <- formas[i]
    columna <- columnas[i]
    gradual <- grepl("Gradual", nombre)

    if (gradual) {
      objetivo <- function(delta) {
        xr <- crear_xreg_intervencion(fechas, fecha_intervencion,
                                       delta = delta, retardo = retardo)[,
          columna, drop = FALSE]
        ajuste <- tryCatch(ajustar(xr), error = function(e) NULL)
        if (is.null(ajuste)) return(Inf)
        aicc_intervencion(ajuste, parametros_adicionales = 1L)
      }
      optimo <- stats::optimize(objetivo, interval = intervalo_delta)
      if (!is.finite(optimo$objective)) {
        stop("No fue posible estimar la respuesta gradual: revise el orden del ruido y el intervalo de delta.",
             call. = FALSE)
      }
      delta_i <- optimo$minimum
      delta_optimo[nombre] <- delta_i
    } else {
      delta_i <- 0.7
    }

    xr <- crear_xreg_intervencion(fechas, fecha_intervencion,
                                   delta = delta_i, retardo = retardo)[,
      columna, drop = FALSE]
    colnames(xr) <- "intervencion"
    ajuste <- ajustar(xr)
    modelos[[nombre]] <- ajuste
    regresores[[nombre]] <- combinar_xreg(xreg_base, xr)
    regresores_evento[[nombre]] <- xr
    aicc[nombre] <- aicc_intervencion(
      ajuste, parametros_adicionales = if (gradual) 1L else 0L
    )
  }

  tabla <- data.frame(
    intervencion = names(aicc),
    forma = c("Sin regresor", "Escalon", "Pulso", "Escalon filtrado", "Pulso filtrado"),
    delta = c(NA_real_, unname(delta_optimo[c("Abrupta permanente", "Abrupta temporal",
                                              "Gradual permanente", "Gradual temporal")])),
    parametros_adicionales = c(0L, 0L, 0L, 1L, 1L),
    AICc = as.numeric(aicc),
    stringsAsFactors = FALSE
  )
  tabla <- tabla[order(tabla$AICc), , drop = FALSE]
  rownames(tabla) <- NULL
  if (is.null(seleccion_manual)) {
    mejor_nombre <- tabla$intervencion[1]
    origen_seleccion <- "AICc minimo entre las cinco respuestas"
  } else {
    seleccion_manual <- as.character(seleccion_manual)[1]
    if (!seleccion_manual %in% names(modelos)) {
      stop("La intervencion manual debe ser una de: ",
           paste(names(modelos), collapse = ", "), call. = FALSE)
    }
    mejor_nombre <- seleccion_manual
    origen_seleccion <- "Seleccion manual despues de revisar la tabla AICc"
  }
  modelo_elegido <- modelos[[mejor_nombre]]
  xreg_elegido <- regresores[[mejor_nombre]]
  xreg_evento_elegido <- regresores_evento[[mejor_nombre]]

  if (is.null(xreg_evento_elegido)) {
    beta <- NA_real_
    error_estandar <- NA_real_
    efecto <- rep(0, length(y))
  } else {
    beta <- unname(stats::coef(modelo_elegido)["intervencion"])
    matriz_vcov <- tryCatch(stats::vcov(modelo_elegido), error = function(e) NULL)
    error_estandar <- if (!is.null(matriz_vcov) &&
                           "intervencion" %in% rownames(matriz_vcov)) {
      sqrt(matriz_vcov["intervencion", "intervencion"])
    } else NA_real_
    efecto <- as.numeric(xreg_evento_elegido[, 1]) * beta
  }

  delta_elegido <- if (grepl("Gradual", mejor_nombre)) {
    unname(delta_optimo[mejor_nombre])
  } else NA_real_
  serie_ajustada <- stats::ts(as.numeric(y) - efecto, frequency = s)
  orden_ruido <- orden_base[c(1, 3, 4, 6)]
  nombre_orden_ruido <- sprintf(
    "SARIMA(%d,%d,%d)(%d,%d,%d)[%d]",
    orden_base[1], orden_base[2], orden_base[3],
    orden_base[4], orden_base[5], orden_base[6], s
  )

  list(
    modelo_pre = NULL,
    orden_base = orden_base,
    orden_ruido = orden_ruido,
    nombre_orden_ruido = nombre_orden_ruido,
    tabla = tabla,
    modelos = modelos,
    regresores = regresores,
    regresores_evento = regresores_evento,
    xreg_base = xreg_base,
    xreg_evento = xreg_evento_elegido,
    tipo_elegido = mejor_nombre,
    origen_seleccion = origen_seleccion,
    forma_elegida = tabla$forma[match(mejor_nombre, tabla$intervencion)],
    modelo = modelo_elegido,
    xreg = xreg_elegido,
    delta = delta_elegido,
    beta = as.numeric(beta),
    error_estandar = as.numeric(error_estandar),
    efecto = efecto,
    serie_ajustada = serie_ajustada,
    fechas = fechas,
    fecha_intervencion = fecha_intervencion,
    retardo = as.integer(retardo)
  )
}
