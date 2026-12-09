# -----------------------------------------------------------------------------
# 03_integracion.R
# Diferenciacion regular y estacional con HEGY, ADF y ACF/PACF.
# -----------------------------------------------------------------------------

#' Resumir ACF y PACF para rezagos de interes
#' @param serie Serie temporal.
#' @param rezagos Rezagos que se desean reportar.
#' @return Tabla con ACF, PACF y banda aproximada del 95 %.
resumen_acf_pacf <- function(serie, rezagos) {
  x <- as.numeric(stats::na.omit(serie))
  rezagos <- sort(unique(as.integer(rezagos)))
  rezagos <- rezagos[!is.na(rezagos) & rezagos >= 1L & rezagos < length(x)]
  if (!length(rezagos)) return(data.frame())

  n <- length(x)
  lag_max <- max(rezagos)
  ac_completa <- as.numeric(stats::acf(x, lag.max = lag_max, plot = FALSE)$acf)[-1L]
  pac_completa <- as.numeric(stats::pacf(x, lag.max = lag_max, plot = FALSE)$acf)
  # Bandas aproximadas de Bartlett para la ACF: el error estandar crece con
  # la suma de las autocorrelaciones previas al rezago evaluado. Para la PACF
  # se conserva la aproximacion usual bajo ruido blanco.
  banda_acf <- vapply(rezagos, function(k) {
    previos <- if (k > 1L) seq_len(k - 1L) else integer(0)
    1.96 * sqrt((1 + 2 * sum(ac_completa[previos]^2)) / n)
  }, numeric(1))
  banda_pacf <- rep(1.96 / sqrt(n), length(rezagos))
  data.frame(
    rezago = rezagos,
    ACF = ac_completa[rezagos],
    PACF = pac_completa[rezagos],
    banda_ACF_95 = banda_acf,
    banda_PACF_95 = banda_pacf,
    # Alias de compatibilidad para tablas/objetos anteriores de la funcion.
    banda_95 = banda_acf,
    ACF_significativa = abs(ac_completa[rezagos]) > banda_acf,
    PACF_significativa = abs(pac_completa[rezagos]) > banda_pacf
  )
}

#' Prueba aumentada de Dickey-Fuller y contraste complementario KPSS
#'
#' La ADF usa una constante y selecciona el numero de diferencias rezagadas por
#' BIC. La hipotesis nula de ADF es una raiz unitaria; la de KPSS es estacionariedad.
#'
#' @param serie Serie numerica o ts.
#' @param criterio Criterio de seleccion de rezagos ADF.
#' @return Una fila con estadisticos, valores criticos y decisiones.
prueba_raiz_unitaria <- function(serie, criterio = "BIC") {
  if (!requireNamespace("urca", quietly = TRUE)) {
    stop("Instale el paquete 'urca'.", call. = FALSE)
  }
  x <- as.numeric(stats::na.omit(serie))
  if (length(x) < 40L || any(!is.finite(x))) {
    stop("La serie debe tener al menos 40 observaciones finitas.", call. = FALSE)
  }
  criterio <- match.arg(criterio, c("AIC", "BIC", "Fixed"))
  rezagos_max <- floor(12 * (length(x) / 100)^(1 / 4))
  rezagos_max <- max(1L, min(rezagos_max, floor(length(x) / 5)))

  adf <- urca::ur.df(
    x, type = "drift", lags = rezagos_max,
    selectlags = criterio
  )
  kpss <- urca::ur.kpss(x, type = "mu", lags = "short")

  # Con type = "drift", urca::ur.df almacena tau2 como columna de
  # @teststat (la fila se llama "statistic") y tau2 como fila de @cval.
  # Se consulta cada matriz en su orientacion documentada: no se debe buscar
  # tau2 en rownames(@teststat), porque ese nombre no existe en esa matriz.
  if (!"tau2" %in% colnames(adf@teststat)) {
    stop("La salida ADF no contiene la columna tau2 esperada para type = 'drift'.",
         call. = FALSE)
  }
  if (!"tau2" %in% rownames(adf@cval) || !"5pct" %in% colnames(adf@cval)) {
    stop("La salida ADF no contiene el valor critico tau2 al 5%.",
         call. = FALSE)
  }
  adf_est <- as.numeric(adf@teststat[1, "tau2"])
  adf_crit <- as.numeric(adf@cval["tau2", "5pct"])
  if (length(adf_est) != 1L || !is.finite(adf_est) ||
      length(adf_crit) != 1L || !is.finite(adf_crit)) {
    stop("La prueba ADF devolvio un estadistico o valor critico no finito.",
         call. = FALSE)
  }
  rezagos_elegidos <- tryCatch(as.integer(adf@lags), error = function(e) NA_integer_)
  kpss_est <- as.numeric(kpss@teststat)
  kpss_crit <- as.numeric(kpss@cval[1, "5pct"])

  data.frame(
    n = length(x),
    rezagos_ADF_maximos = rezagos_max,
    rezagos_ADF_elegidos = rezagos_elegidos,
    criterio_ADF = criterio,
    ADF_estadistico = adf_est,
    ADF_critico_5 = adf_crit,
    ADF_rechaza_raiz = adf_est < adf_crit,
    KPSS_estadistico = kpss_est,
    KPSS_critico_5 = kpss_crit,
    KPSS_no_rechaza_estacionariedad = kpss_est < kpss_crit,
    estacionaria_por_ambas = (adf_est < adf_crit) && (kpss_est < kpss_crit)
  )
}

#' Aplicar HEGY, ADF y lectura de ACF/PACF para documentar la integracion
#'
#' HEGY y la persistencia de la ACF/PACF se reportan como evidencia para D,
#' pero el flujo no adopta D automaticamente: estima las ramas D=0 y D=1.
#' Para el proyecto se conserva d=0 y se documentan las pruebas regulares.
#'
#' @param serie Serie transformada anterior a la intervencion.
#' @param periodo Periodo estacional de la serie.
#' @param alpha Nivel de significancia.
#' @param maxlag_hegy Maximo de rezagos aumentados para HEGY.
#' @return Lista con pruebas, ACF/PACF y ordenes de diferenciacion.
evaluar_integracion <- function(serie, periodo = stats::frequency(serie),
                                alpha = 0.05, maxlag_hegy = NULL) {
  if (!requireNamespace("uroot", quietly = TRUE)) {
    stop("Instale el paquete 'uroot' (version 2.0.0 o posterior) para aplicar HEGY.",
         call. = FALSE)
  }
  if (utils::packageVersion("uroot") < "2.0.0") {
    stop("Actualice 'uroot' a la version 2.0.0 o posterior para periodicidad semanal.",
         call. = FALSE)
  }
  if (!requireNamespace("urca", quietly = TRUE)) {
    stop("Instale el paquete 'urca'.", call. = FALSE)
  }

  periodo <- as.integer(periodo)
  x <- stats::ts(as.numeric(serie), frequency = periodo)
  if (length(x) < 100L || is.na(periodo) || periodo < 2L) {
    stop("La serie es demasiado corta o no tiene periodo estacional valido.",
         call. = FALSE)
  }
  if (is.null(maxlag_hegy)) {
    maxlag_hegy <- floor(12 * (length(x) / 100)^(1 / 4))
  }
  maxlag_hegy <- max(1L, min(as.integer(maxlag_hegy), floor(length(x) / 10)))

  # Especificacion principal: constante e indicadores estacionales. La version
  # con tendencia se conserva para revisar sensibilidad de la decision.
  hegy_base <- uroot::hegy.test(
    x, deterministic = c(1, 0, 1),
    lag.method = "BIC", maxlag = maxlag_hegy, pvalue = "RS"
  )
  hegy_tendencia <- uroot::hegy.test(
    x, deterministic = c(1, 1, 1),
    lag.method = "BIC", maxlag = maxlag_hegy, pvalue = "RS"
  )

  extraer_hegy <- function(obj, especificacion) {
    etiquetas <- names(obj$statistics)
    if (is.null(etiquetas)) etiquetas <- names(obj$pvalues)
    data.frame(
      especificacion = especificacion,
      estadistico = etiquetas,
      valor = as.numeric(obj$statistics[etiquetas]),
      valor_p = as.numeric(obj$pvalues[etiquetas]),
      rezagos_elegidos = as.integer(obj$lag.order),
      stringsAsFactors = FALSE
    )
  }
  tabla_hegy <- rbind(
    extraer_hegy(hegy_base, "Constante y dummies estacionales"),
    extraer_hegy(hegy_tendencia, "Constante, tendencia y dummies estacionales")
  )

  extraer_pares <- function(obj) {
    p <- obj$pvalues
    etiquetas <- grep("^F_[0-9]+:[0-9]+$", names(p), value = TRUE)
    extremos <- lapply(etiquetas, function(z) {
      as.integer(strsplit(sub("^F_", "", z), ":", fixed = TRUE)[[1]])
    })
    es_par <- vapply(extremos, function(ab) {
      length(ab) == 2L && diff(ab) == 1L
    }, logical(1))
    p[etiquetas[es_par]]
  }
  p_pares <- extraer_pares(hegy_base)
  p_pares_tendencia <- extraer_pares(hegy_tendencia)
  etiqueta_conjunta <- paste0("F_2:", periodo)
  p_conjunta <- unname(hegy_base$pvalues[etiqueta_conjunta])
  p_conjunta_tendencia <- unname(hegy_tendencia$pvalues[etiqueta_conjunta])
  if (!length(p_pares) || length(p_conjunta) != 1L ||
      !is.finite(p_conjunta)) {
    stop("La salida HEGY no contiene los contrastes estacionales esperados.",
         call. = FALSE)
  }

  # Para aplicar (1-B^m) se considera el contraste conjunto de todas las
  # frecuencias estacionales, no solo el resultado aislado de un par.
  D_hegy <- as.integer(p_conjunta > alpha)
  D_sensibilidad <- if (length(p_conjunta_tendencia) == 1L &&
    is.finite(p_conjunta_tendencia)) {
    as.integer(p_conjunta_tendencia > alpha)
  } else NA_integer_

  # La serie ya se evalua con d = 0: la persistencia estacional se inspecciona
  # en la serie en niveles transformada, sin introducir una diferencia regular
  # adicional solo para calcular la ACF/PACF.
  serie_solo_regular <- x
  max_multiplos <- min(4L, floor((length(serie_solo_regular) - 1L) / periodo))
  rezagos_estacionales <- if (max_multiplos > 0L) {
    periodo * seq_len(max_multiplos)
  } else integer(0)
  acf_pacf_estacional <- resumen_acf_pacf(
    serie_solo_regular, rezagos_estacionales
  )
  primeros_estacionales <- seq_len(min(4L, nrow(acf_pacf_estacional)))
  acf_apoya_D <- length(primeros_estacionales) >= 2L &&
    sum(acf_pacf_estacional$ACF[primeros_estacionales] >
          acf_pacf_estacional$banda_ACF_95[primeros_estacionales], na.rm = TRUE) >= 2L
  # La decision combinada se conserva como resumen diagnostico provisional.
  # La etapa de identificacion final construye SIEMPRE ambas ramas D=0 y D=1;
  # HEGY no se utiliza para descartar de antemano la alternativa D=1.
  D <- as.integer(D_hegy == 1L && acf_apoya_D)

  # Evaluar ADF y ACF en cada etapa regular. La ADF contrasta la raiz
  # unitaria; la ACF confirma si queda persistencia temporal apreciable.
  evaluar_regular <- function(z) {
    prueba <- prueba_raiz_unitaria(z, criterio = "BIC")
    rezagos <- seq_len(min(10L, length(z) - 1L))
    tabla_acf <- resumen_acf_pacf(z, rezagos)
    primeros <- seq_len(min(6L, nrow(tabla_acf)))
    persistencia <- length(primeros) >= 3L &&
      tabla_acf$ACF[1] > tabla_acf$banda_ACF_95[1] &&
      sum(tabla_acf$ACF[primeros] > tabla_acf$banda_ACF_95[primeros],
          na.rm = TRUE) >= 3L
    lag1_negativa <- nrow(tabla_acf) >= 1L &&
      tabla_acf$ACF[1] < -tabla_acf$banda_ACF_95[1]
    list(
      prueba = prueba,
      acf_pacf = tabla_acf,
      persistencia = isTRUE(persistencia),
      lag1_negativa = isTRUE(lag1_negativa)
    )
  }

  # La primera evaluacion se hace despues de la diferencia estacional
  # seleccionada. Solo se aplica d=1 cuando ADF y ACF coinciden.
  serie_D <- if (D == 1L) diff(x, lag = periodo, differences = 1L) else x
  evaluacion_d0 <- evaluar_regular(serie_D)
  adf_sugiere_d <- as.integer(!evaluacion_d0$prueba$ADF_rechaza_raiz)
  acf_apoya_d <- evaluacion_d0$persistencia
  d <- 0L
  evaluacion_d1 <- NULL
  d2_apoyado <- FALSE

  if (adf_sugiere_d == 1L && acf_apoya_d) {
    d <- 1L
    serie_d1 <- diff(serie_D, differences = 1L)
    evaluacion_d1 <- evaluar_regular(serie_d1)
    aun_no_estacionaria <-
      !evaluacion_d1$prueba$ADF_rechaza_raiz &&
      evaluacion_d1$persistencia

    # La segunda diferencia se reserva para persistencia confirmada. Una
    # ACF(1) negativa y significativa despues de d=1 sugiere sobrediferencia.
    d2_apoyado <- aun_no_estacionaria && !evaluacion_d1$lag1_negativa
    if (d2_apoyado) d <- 2L
  }

  serie_candidata <- aplicar_diferencias(x, d = d, D = D,
                                          periodo = periodo)
  acf_pacf_regular <- evaluacion_d0$acf_pacf
  primeros_regulares <- seq_len(min(6L, nrow(acf_pacf_regular)))
  pacf_apoya_estructura_ar <- any(
    abs(acf_pacf_regular$PACF[primeros_regulares]) >
      acf_pacf_regular$banda_PACF_95[primeros_regulares], na.rm = TRUE
  )
  acf_pacf_d1 <- if (!is.null(evaluacion_d1)) {
    evaluacion_d1$acf_pacf
  } else data.frame()
  prueba_adf <- evaluacion_d0$prueba
  prueba_adf_d1 <- if (!is.null(evaluacion_d1)) {
    evaluacion_d1$prueba
  } else NULL
  prueba_final <- prueba_raiz_unitaria(serie_candidata, criterio = "BIC")
  acf_pacf_final <- resumen_acf_pacf(
    serie_candidata,
    seq_len(min(4L * periodo, length(serie_candidata) - 1L))
  )

  decision_d0 <- if (adf_sugiere_d == 1L && acf_apoya_d) {
    "ADF no rechaza y ACF persiste: se aplica una diferencia y se vuelve a evaluar"
  } else if (adf_sugiere_d == 0L && !acf_apoya_d) {
    "ADF rechaza y ACF no muestra persistencia: se conserva d = 0"
  } else {
    "ADF y ACF discrepan: se conserva d = 0 y se reporta la discrepancia"
  }
  decision_d1 <- if (is.null(evaluacion_d1)) {
    "No se requiere segunda evaluacion: la primera etapa no justifico d = 1"
  } else if (d == 2L) {
    "ADF no rechaza y ACF persiste despues de d = 1; no hay ACF(1) negativa significativa: se aplica d = 2"
  } else if (evaluacion_d1$lag1_negativa) {
    "La ACF(1) es negativa y significativa despues de d = 1: se evita sobrediferenciar y se conserva d = 1"
  } else if (evaluacion_d1$prueba$ADF_rechaza_raiz &&
             !evaluacion_d1$persistencia) {
    "ADF rechaza la raiz unitaria y ACF no muestra persistencia despues de d = 1: se conserva d = 1"
  } else {
    "ADF y ACF discrepan despues de d = 1: se conserva d = 1 y no se aplica una segunda diferencia"
  }

  decision_adf_final <- if (prueba_final$ADF_rechaza_raiz) {
    "ADF rechaza raiz unitaria en la serie con orden adoptado"
  } else {
    "ADF no rechaza raiz unitaria en la serie con orden adoptado; revisar la identificacion"
  }
  regular <- data.frame(
    prueba = c("ADF despues de D", "ADF despues de D y d = 1",
               "ADF en la serie con orden adoptado", "KPSS en la serie final"),
    n = c(prueba_adf$n,
          if (is.null(prueba_adf_d1)) NA_integer_ else prueba_adf_d1$n,
          prueba_final$n, prueba_final$n),
    rezagos_ADF_maximos = c(prueba_adf$rezagos_ADF_maximos,
      if (is.null(prueba_adf_d1)) NA_integer_ else prueba_adf_d1$rezagos_ADF_maximos,
      prueba_final$rezagos_ADF_maximos, NA_integer_),
    rezagos_ADF_elegidos = c(prueba_adf$rezagos_ADF_elegidos,
      if (is.null(prueba_adf_d1)) NA_integer_ else prueba_adf_d1$rezagos_ADF_elegidos,
      prueba_final$rezagos_ADF_elegidos, NA_integer_),
    estadistico = c(prueba_adf$ADF_estadistico,
      if (is.null(prueba_adf_d1)) NA_real_ else prueba_adf_d1$ADF_estadistico,
      prueba_final$ADF_estadistico, prueba_final$KPSS_estadistico),
    critico_5 = c(prueba_adf$ADF_critico_5,
      if (is.null(prueba_adf_d1)) NA_real_ else prueba_adf_d1$ADF_critico_5,
      prueba_final$ADF_critico_5, prueba_final$KPSS_critico_5),
    decision = c(decision_d0, decision_d1, decision_adf_final,
      if (prueba_final$KPSS_no_rechaza_estacionariedad) {
        "KPSS no rechaza estacionariedad en la serie final"
      } else {
        "KPSS rechaza estacionariedad en la serie final; revisar especificacion"
      }),
    stringsAsFactors = FALSE
  )

  D_sugerido_tendencia <- if (is.na(D_sensibilidad)) NA_integer_ else
    as.integer(D_sensibilidad == 1L && acf_apoya_D)
  estacional <- data.frame(
    especificacion = c("Sin tendencia", "Con tendencia"),
    contraste_conjunto = etiqueta_conjunta,
    valor_p = c(p_conjunta, p_conjunta_tendencia),
    D_sugerido_por_HEGY = c(D_hegy, D_sensibilidad),
    ACF_persistente = c(acf_apoya_D, acf_apoya_D),
    D_sugerido_combinado = c(D, D_sugerido_tendencia),
    D_adoptado = c(NA_integer_, NA_integer_),
    alternativas_estimadas = c("D=0 y D=1", "D=0 y D=1"),
    decision_final = c("Pendiente de revision interactiva", "Pendiente de revision interactiva"),
    stringsAsFactors = FALSE
  )

  list(
    regular = regular,
    estacional = estacional,
    hegy = tabla_hegy,
    p_hegy_estacionales = p_pares,
    p_hegy_estacionales_tendencia = p_pares_tendencia,
    p_hegy_conjunta = p_conjunta,
    p_hegy_conjunta_tendencia = p_conjunta_tendencia,
    prueba_adf = prueba_adf,
    prueba_adf_d1 = prueba_adf_d1,
    prueba_adf_final = prueba_final,
    acf_pacf_estacional = acf_pacf_estacional,
    acf_pacf_regular = acf_pacf_regular,
    acf_pacf_d1 = acf_pacf_d1,
    acf_pacf_final = acf_pacf_final,
    D_hegy = D_hegy,
    D_sugerido = D,
    d_sugerido = d,
    d_sugerido_adf = adf_sugiere_d,
    d2_sugerido = as.integer(d2_apoyado),
    acf_apoya_D = acf_apoya_D,
    acf_apoya_d = acf_apoya_d,
    acf_apoya_d2 = if (is.null(evaluacion_d1)) NA else evaluacion_d1$persistencia,
    acf_lag1_negativa_d1 = if (is.null(evaluacion_d1)) NA else evaluacion_d1$lag1_negativa,
    pacf_apoya_estructura_ar = pacf_apoya_estructura_ar,
    concordancia_D = if (is.na(D_sensibilidad)) {
      "No se obtuvo una decision HEGY con la especificacion que incluye tendencia"
    } else if (D_hegy == D_sensibilidad) {
      "El contraste conjunto HEGY coincide al incluir tendencia"
    } else {
      "El contraste conjunto HEGY cambia al incluir tendencia"
    },
    concordancia_acf_D = if (D_hegy == as.integer(acf_apoya_D)) {
      "HEGY y ACF apoyan la misma decision estacional; aun asi se documentan ambas ramas D=0 y D=1"
    } else {
      "HEGY y ACF discrepan; por diseño se estiman y revisan ambas alternativas D=0 y D=1"
    },
    D_alternativas = c(0L, 1L),
    regla_seleccion_D = "No se fija D automaticamente: se identifican por separado modelos con D=0 y D=1 para revision del analista",
    concordancia_acf_d = if (adf_sugiere_d == as.integer(acf_apoya_d)) {
      if (d == 2L) {
        "ADF y ACF justifican d = 1; una segunda evaluacion tambien confirma persistencia y no muestra senal de sobrediferenciacion"
      } else {
        "ADF y ACF apoyan la misma decision regular en la primera etapa"
      }
    } else {
      "ADF y ACF no coinciden; se conserva d = 0 para evitar una diferencia no corroborada"
    },
    concordancia_d2 = decision_d1,
    alpha = alpha,
    maxlag_hegy = maxlag_hegy,
    serie_pre = x,
    serie_diferencia_estacional = serie_D,
    serie_candidata = serie_candidata
  )
}

#' Aplicar diferencias regular y estacional
#' @param serie Serie original o transformada.
#' @param d Orden de diferencia regular (0, 1 o 2).
#' @param D Orden de diferencia estacional (0 o 1).
#' @param periodo Periodo estacional.
#' @return Serie diferenciada.
aplicar_diferencias <- function(serie, d = 0, D = 0,
                                periodo = stats::frequency(serie)) {
  if (length(d) != 1L || is.na(d) || d < 0 || d > 2 || d != as.integer(d)) {
    stop("'d' debe ser 0, 1 o 2.", call. = FALSE)
  }
  if (length(D) != 1L || is.na(D) || D < 0 || D > 1 || D != as.integer(D)) {
    stop("'D' debe ser 0 o 1.", call. = FALSE)
  }
  resultado <- serie
  if (D > 0) resultado <- diff(resultado, lag = periodo, differences = D)
  if (d > 0) resultado <- diff(resultado, differences = d)
  resultado
}
