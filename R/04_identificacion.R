# -----------------------------------------------------------------------------
# 04_identificacion.R
# ACF, PACF y EACF de la serie estacionaria.
# -----------------------------------------------------------------------------

#' Calcular ACF, PACF y EACF muestrales
#'
#' La EACF se usa como herramienta exploratoria adicional para sugerir pares
#' (p,q); la decision final se toma contrastando candidatos con criterios de
#' informacion en una muestra y especificacion comparables.
#'
#' @param serie Serie ya diferenciada.
#' @param lag_max Rezago maximo para ACF y PACF.
#' @param ar_max Orden AR maximo de la EACF.
#' @param ma_max Orden MA maximo de la EACF.
#' @return Lista con objetos ACF/PACF y matriz EACF.
identificar_serie <- function(serie, lag_max = 4 * stats::frequency(serie),
                              ar_max = 6, ma_max = 6) {
  if (!requireNamespace("TSA", quietly = TRUE)) {
    stop("Instale el paquete 'TSA' para calcular la EACF.", call. = FALSE)
  }
  x <- as.numeric(stats::na.omit(serie))
  if (length(x) < 30L) stop("Serie demasiado corta para identificar.", call. = FALSE)

  acf_obj <- stats::acf(x, lag.max = lag_max, plot = FALSE)
  pacf_obj <- stats::pacf(x, lag.max = lag_max, plot = FALSE)
  eacf_obj <- TSA::eacf(x, ar.max = ar_max, ma.max = ma_max)
  if (is.list(eacf_obj) && !is.null(eacf_obj$eacf)) {
    eacf_mat <- as.matrix(eacf_obj$eacf)
  } else {
    eacf_mat <- as.matrix(eacf_obj)
  }

  list(
    acf = acf_obj,
    pacf = pacf_obj,
    eacf = eacf_mat,
    banda_aproximada = 1.96 / sqrt(length(x)),
    n = length(x),
    lag_max = lag_max
  )
}

#' Graficar ACF y PACF de una serie
#' @param serie Serie a graficar.
#' @param lag_max Rezago maximo.
#' @param titulo Prefijo para los titulos.
graficar_acf_pacf <- function(serie, lag_max = 4 * stats::frequency(serie),
                              titulo = "Serie") {
  if (!requireNamespace("forecast", quietly = TRUE)) {
    stop("Instale el paquete 'forecast'.", call. = FALSE)
  }
  op <- graphics::par(mfrow = c(1, 2))
  on.exit(graphics::par(op), add = TRUE)
  forecast::Acf(serie, lag.max = lag_max, main = paste("ACF -", titulo),
                xlab = "Rezago", ylab = "Autocorrelacion")
  forecast::Pacf(serie, lag.max = lag_max, main = paste("PACF -", titulo),
                 xlab = "Rezago", ylab = "Autocorrelacion parcial")
  invisible(NULL)
}
