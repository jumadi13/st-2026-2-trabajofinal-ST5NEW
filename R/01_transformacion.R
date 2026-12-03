# -----------------------------------------------------------------------------
# 01_transformacion.R
# Perfil de Box-Cox y transformacion inversa.
# -----------------------------------------------------------------------------

#' Estimar lambda de Box-Cox en la muestra completa y antes de la intervencion
#'
#' La estimacion principal se hace solo con las observaciones anteriores a la
#' fecha de intervencion, para evitar que el cambio extraordinario de nivel
#' determine la transformacion.
#'
#' @param serie Serie positiva.
#' @param fechas Vector de fechas alineado con la serie.
#' @param fecha_intervencion Fecha a partir de la cual comienza la intervencion.
#' @param metodo Metodo de forecast::BoxCox.lambda (por defecto, "guerrero").
#' @return Lista con los dos estimadores, el lambda utilizado y la muestra previa.
perfil_lambda <- function(serie,
                          fechas,
                          fecha_intervencion,
                          metodo = "guerrero") {
  if (!requireNamespace("forecast", quietly = TRUE)) {
    stop("Instale el paquete 'forecast'.", call. = FALSE)
  }
  x <- as.numeric(serie)
  fechas <- as.Date(fechas)
  fecha_intervencion <- as.Date(fecha_intervencion)
  if (length(x) != length(fechas)) {
    stop("'serie' y 'fechas' deben tener la misma longitud.", call. = FALSE)
  }
  if (any(!is.finite(x)) || any(x <= 0)) {
    stop("Box-Cox requiere observaciones positivas y finitas.", call. = FALSE)
  }

  indice_pre <- which(fechas < fecha_intervencion)
  if (length(indice_pre) < 30L) {
    stop("No hay suficientes observaciones anteriores a la intervencion.",
         call. = FALSE)
  }
  x_pre <- stats::ts(x[indice_pre], frequency = stats::frequency(serie))
  lambda_total <- forecast::BoxCox.lambda(serie, method = metodo)
  lambda_pre <- forecast::BoxCox.lambda(x_pre, method = metodo)

  tabla <- data.frame(
    muestra = c("Serie completa", "Antes de la intervencion"),
    lambda = c(lambda_total, lambda_pre),
    n = c(length(x), length(x_pre))
  )

  list(
    tabla = tabla,
    lambda_total = as.numeric(lambda_total),
    lambda_pre = as.numeric(lambda_pre),
    lambda_usado = as.numeric(lambda_pre),
    indice_pre = indice_pre,
    serie_pre = x_pre
  )
}

#' Aplicar la transformacion de Box-Cox
#' @param serie Serie estrictamente positiva.
#' @param lambda Parametro de transformacion.
#' @return Serie transformada.
boxcox_tr <- function(serie, lambda) {
  if (!requireNamespace("forecast", quietly = TRUE)) {
    stop("Instale el paquete 'forecast'.", call. = FALSE)
  }
  if (any(as.numeric(serie) <= 0, na.rm = TRUE)) {
    stop("Box-Cox requiere observaciones positivas.", call. = FALSE)
  }
  forecast::BoxCox(serie, lambda = lambda)
}

#' Revertir una transformacion de Box-Cox
#' @param x Serie o vector transformado.
#' @param lambda Parametro usado en la transformacion.
#' @return Serie o vector en la escala original.
boxcox_inv <- function(x, lambda) {
  if (!requireNamespace("forecast", quietly = TRUE)) {
    stop("Instale el paquete 'forecast'.", call. = FALSE)
  }
  forecast::InvBoxCox(x, lambda = lambda)
}
