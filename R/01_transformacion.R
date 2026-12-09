# -----------------------------------------------------------------------------
# 01_transformacion.R
# Perfil de verosimilitud de Box-Cox y transformacion inversa.
# -----------------------------------------------------------------------------

#' Calcular la suma de cuadrados de un AR auxiliar para un lambda dado
#'
#' La serie transformada se normaliza por su media geometrica y se filtra con
#' una diferencia regular y otra estacional antes de estimar un AR(p).
#'
#' @param x Vector positivo de observaciones.
#' @param lambda Parametro Box-Cox.
#' @param periodo Periodo estacional.
#' @param p Orden del AR auxiliar.
#' @return Suma de cuadrados residual y numero efectivo de observaciones.
boxcox_perfil_ar <- function(x, lambda, periodo, p = 4L) {
  x <- as.numeric(x)
  if (length(x) < p + periodo + 10L || any(!is.finite(x)) || any(x <= 0)) {
    stop("La muestra debe contener suficientes observaciones positivas y finitas.",
         call. = FALSE)
  }
  if (length(p) != 1L || is.na(p) || p < 1L || p != as.integer(p)) {
    stop("'p' debe ser un entero positivo.", call. = FALSE)
  }
  g <- exp(mean(log(x)))
  z <- if (abs(lambda) < 1e-8) {
    g * log(x / g)
  } else {
    g * ((x / g)^lambda - 1) / lambda
  }

  w <- diff(diff(z, lag = periodo))
  X <- stats::embed(w, p + 1L)
  ajuste <- stats::lm.fit(
    x = cbind(1, X[, -1, drop = FALSE]),
    y = X[, 1]
  )
  list(
    S = sum(ajuste$residuals^2),
    nstar = nrow(X)
  )
}

#' Estimar lambda con un perfil de verosimilitud para la muestra de referencia
#'
#' Se compara H0: lambda = 1 frente a una transformacion libre. La decision usa
#' el intervalo de compatibilidad al 95 %, la sensibilidad del perfil al orden
#' del AR auxiliar y la estabilidad de la dispersion en dos mitades.
#'
#' @param serie Serie positiva, numerica o ts.
#' @param fechas Fechas alineadas con la serie.
#' @param fecha_intervencion Fecha de referencia definida para la muestra del perfil.
#' @param periodo Periodo estacional.
#' @param p_aux Orden principal del AR auxiliar.
#' @param p_sens Ordenes usados en el analisis de sensibilidad.
#' @param lambda_limites Limites iniciales de la rejilla de lambda.
#' @param paso_lambda Separacion entre valores de la rejilla.
#' @return Lista con perfil, intervalo, sensibilidad, diagnostico de dispersion
#'   y lambda seleccionado.
perfil_lambda <- function(serie,
                          fechas,
                          fecha_intervencion,
                          periodo = stats::frequency(serie),
                          p_aux = 4L,
                          p_sens = 2:6,
                          lambda_limites = c(-4, 4),
                          paso_lambda = 0.04) {
  x <- as.numeric(serie)
  fechas <- as.Date(fechas)
  fecha_intervencion <- as.Date(fecha_intervencion)
  if (length(x) != length(fechas)) {
    stop("'serie' y 'fechas' deben tener la misma longitud.", call. = FALSE)
  }
  if (any(!is.finite(x)) || any(x <= 0)) {
    stop("El perfil Box-Cox requiere observaciones positivas y finitas.",
         call. = FALSE)
  }
  if (length(periodo) != 1L || periodo < 2L || periodo != as.integer(periodo)) {
    stop("'periodo' debe ser un entero mayor o igual que 2.", call. = FALSE)
  }

  indice_pre <- which(fechas < fecha_intervencion)
  if (length(indice_pre) <= periodo + max(p_sens) + 20L) {
    stop("La muestra definida para el perfil no tiene longitud suficiente.",
         call. = FALSE)
  }
  x_pre <- x[indice_pre]

  critico <- stats::qchisq(0.95, df = 1)
  limites <- as.numeric(lambda_limites)
  if (length(limites) != 2L || limites[1] >= limites[2]) {
    stop("'lambda_limites' debe contener dos extremos crecientes.", call. = FALSE)
  }

  calcular_perfil <- function(p) {
    extremos <- limites
    for (intento in 1:5) {
      rejilla <- seq(extremos[1], extremos[2], by = paso_lambda)
      S <- vapply(rejilla, function(lam) {
        boxcox_perfil_ar(x_pre, lam, periodo = periodo, p = p)$S
      }, numeric(1))
      minimo <- which.min(S)
      G <- boxcox_perfil_ar(x_pre, 1, periodo, p)$nstar * log(S / min(S))
      compatibles <- which(G <= critico)
      contenido <- length(compatibles) > 0L &&
        min(compatibles) > 1L && max(compatibles) < length(rejilla) &&
        minimo > 1L && minimo < length(rejilla)
      if (contenido || intento == 5L) break
      amplitud <- diff(extremos)
      extremos <- extremos + c(-amplitud, amplitud)
    }
    if (!length(compatibles)) {
      stop("No se obtuvo un intervalo de compatibilidad para lambda.",
           call. = FALSE)
    }
    nstar <- boxcox_perfil_ar(x_pre, 1, periodo, p)$nstar
    list(
      rejilla = rejilla,
      S = S,
      G = G,
      nstar = nstar,
      lambda_hat = rejilla[minimo],
      intervalo = range(rejilla[compatibles]),
      G1 = nstar * log(boxcox_perfil_ar(x_pre, 1, periodo, p)$S / min(S)),
      rejilla_ampliada = !identical(as.numeric(extremos), as.numeric(limites))
    )
  }

  principal <- calcular_perfil(p_aux)
  tabla_perfil <- data.frame(
    lambda = principal$rejilla,
    G = principal$G,
    compatible = principal$G <= critico
  )

  lambda_interes <- c(-1, 0, 0.5, 1, 2)
  S_interes <- vapply(lambda_interes, function(lam) {
    boxcox_perfil_ar(x_pre, lam, periodo, p_aux)$S
  }, numeric(1))
  tabla_interes <- data.frame(
    lambda = lambda_interes,
    G = principal$nstar * log(S_interes / min(principal$S)),
    compatible = principal$nstar * log(S_interes / min(principal$S)) <= critico
  )

  sensibilidad <- do.call(rbind, lapply(p_sens, function(p) {
    perfil <- if (p == p_aux) principal else calcular_perfil(p)
    data.frame(
      p_auxiliar = p,
      n_efectivo = perfil$nstar,
      lambda_hat = perfil$lambda_hat,
      lambda_min_compatible = perfil$intervalo[1],
      lambda_max_compatible = perfil$intervalo[2],
      G_lambda_1 = perfil$G1,
      valor_p_lambda_1 = stats::pchisq(perfil$G1, df = 1, lower.tail = FALSE)
    )
  }))

  # Comprobacion descriptiva de la dispersion sobre la serie transformada
  # con el maximo del perfil, despues de retirar nivel y ciclo estacional.
  g_pre <- exp(mean(log(x_pre)))
  lambda_diag <- principal$lambda_hat
  z_pre <- if (abs(lambda_diag) < 1e-8) {
    g_pre * log(x_pre / g_pre)
  } else {
    g_pre * ((x_pre / g_pre)^lambda_diag - 1) / lambda_diag
  }
  w_pre <- diff(diff(z_pre, lag = periodo))
  nivel_alineado <- z_pre[(periodo + 2L):length(z_pre)]
  mitad <- floor(length(w_pre) / 2)
  i1 <- seq_len(mitad)
  i2 <- (mitad + 1L):length(w_pre)
  sd_1 <- stats::sd(w_pre[i1])
  sd_2 <- stats::sd(w_pre[i2])
  dispersion <- data.frame(
    mitad = c("Primera", "Segunda"),
    n = c(length(i1), length(i2)),
    media_transformada = c(mean(nivel_alineado[i1]), mean(nivel_alineado[i2])),
    desviacion_diferencias = c(sd_1, sd_2)
  )
  razon_sd <- if (is.finite(min(sd_1, sd_2)) && min(sd_1, sd_2) > 0) {
    max(sd_1, sd_2) / min(sd_1, sd_2)
  } else NA_real_

  compatible_1 <- principal$G1 <= critico
  lambdas_sencillos <- tabla_interes$lambda[tabla_interes$compatible &
                                             tabla_interes$lambda %in% c(0, 0.5)]
  if (compatible_1) {
    lambda_usado <- 1
    regla <- "lambda = 1 es compatible al 95 %; se conserva la escala original"
  } else if (length(lambdas_sencillos)) {
    lambda_usado <- lambdas_sencillos[which.min(
      abs(lambdas_sencillos - principal$lambda_hat)
    )]
    regla <- "lambda = 1 se rechaza; se elige la transformacion simple compatible mas cercana al perfil"
  } else {
    lambda_usado <- principal$lambda_hat
    regla <- "lambda = 1 y las transformaciones simples no son compatibles; se usa el maximo del perfil"
  }

  tabla_resumen <- data.frame(
    muestra = "Muestra de referencia",
    n = length(x_pre),
    p_auxiliar = p_aux,
    n_efectivo = principal$nstar,
    lambda_hat = principal$lambda_hat,
    lambda_min_compatible = principal$intervalo[1],
    lambda_max_compatible = principal$intervalo[2],
    G_lambda_1 = principal$G1,
    valor_p_lambda_1 = stats::pchisq(principal$G1, df = 1, lower.tail = FALSE),
    lambda_usado = lambda_usado
  )

  list(
    tabla = tabla_resumen,
    tabla_interes = tabla_interes,
    perfil = tabla_perfil,
    sensibilidad = sensibilidad,
    dispersion = dispersion,
    razon_sd = razon_sd,
    critico = critico,
    lambda_hat = principal$lambda_hat,
    intervalo = principal$intervalo,
    rejilla_ampliada = principal$rejilla_ampliada,
    G_lambda_1 = principal$G1,
    valor_p_lambda_1 = stats::pchisq(principal$G1, df = 1, lower.tail = FALSE),
    lambda_usado = as.numeric(lambda_usado),
    regla_lambda = regla,
    indice_pre = indice_pre,
    serie_pre = stats::ts(x_pre, frequency = periodo),
    periodo = as.integer(periodo),
    p_auxiliar = as.integer(p_aux)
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
