# -----------------------------------------------------------------------------
# 03_integracion.R
# Pruebas de raiz unitaria y decisiones de diferenciacion.
# -----------------------------------------------------------------------------

#' Pruebas ADF y KPSS para una serie
#'
#' ADF: H0 de raiz unitaria. KPSS: H0 de estacionariedad alrededor de una media.
#' Se informa el estadistico, el valor critico al 5 % y la decision.
#'
#' @param serie Serie numerica o ts.
#' @return Una fila con estadisticos y decisiones.
prueba_raiz_unitaria <- function(serie) {
  if (!requireNamespace("urca", quietly = TRUE)) {
    stop("Instale el paquete 'urca'.", call. = FALSE)
  }
  x <- as.numeric(stats::na.omit(serie))
  if (length(x) < 40L || any(!is.finite(x))) {
    stop("La serie debe tener al menos 40 observaciones finitas.", call. = FALSE)
  }
  rezagos_max <- floor(12 * (length(x) / 100)^(1 / 4))
  rezagos_max <- max(1L, min(rezagos_max, floor(length(x) / 5)))

  adf <- urca::ur.df(x, type = "drift", lags = rezagos_max,
                     selectlags = "AIC")
  kpss <- urca::ur.kpss(x, type = "mu", lags = "short")

  adf_est <- as.numeric(adf@teststat[1, "tau2"])
  adf_crit <- as.numeric(adf@cval["tau2", "5pct"])
  kpss_est <- as.numeric(kpss@teststat)
  kpss_crit <- as.numeric(kpss@cval[1, "5pct"])

  data.frame(
    n = length(x),
    rezagos_ADF_maximos = rezagos_max,
    ADF_estadistico = adf_est,
    ADF_critico_5 = adf_crit,
    ADF_rechaza_raiz = adf_est < adf_crit,
    KPSS_estadistico = kpss_est,
    KPSS_critico_5 = kpss_crit,
    KPSS_no_rechaza_estacionariedad = kpss_est < kpss_crit,
    estacionaria_por_ambas = (adf_est < adf_crit) && (kpss_est < kpss_crit)
  )
}

#' Resumir el numero sugerido de diferencias regulares y estacionales
#'
#' La decision combina pruebas complementarias; se conserva la tabla completa
#' para que las posibles discrepancias no queden ocultas. Como regla operativa
#' conservadora se toma el maximo orden sugerido por las pruebas de cada tipo,
#' y luego se comprueba la estacionariedad de la serie diferenciada.
#'
#' @param serie Serie transformada y, si corresponde, ajustada por intervencion.
#' @return Lista con tablas de diferencias regulares y estacionales, y sugerencias.
evaluar_integracion <- function(serie) {
  if (!requireNamespace("forecast", quietly = TRUE)) {
    stop("Instale el paquete 'forecast'.", call. = FALSE)
  }
  regular <- data.frame(
    prueba = c("ADF", "KPSS", "Phillips-Perron"),
    diferencias = c(
      forecast::ndiffs(serie, test = "adf", max.d = 2),
      forecast::ndiffs(serie, test = "kpss", max.d = 2),
      forecast::ndiffs(serie, test = "pp", max.d = 2)
    )
  )
  estacional <- data.frame(
    prueba = c("Seas", "OCSB"),
    diferencias = c(
      forecast::nsdiffs(serie, test = "seas", max.D = 1),
      forecast::nsdiffs(serie, test = "ocsb", max.D = 1)
    )
  )
  list(
    regular = regular,
    estacional = estacional,
    d_sugerido = as.integer(max(regular$diferencias, na.rm = TRUE)),
    D_sugerido = as.integer(max(estacional$diferencias, na.rm = TRUE))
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
  if (length(d) != 1L || d < 0 || d > 2 || d != as.integer(d)) {
    stop("'d' debe ser 0, 1 o 2.", call. = FALSE)
  }
  if (length(D) != 1L || D < 0 || D > 1 || D != as.integer(D)) {
    stop("'D' debe ser 0 o 1.", call. = FALSE)
  }
  resultado <- serie
  if (D > 0) resultado <- diff(resultado, lag = periodo, differences = D)
  if (d > 0) resultado <- diff(resultado, differences = d)
  resultado
}
