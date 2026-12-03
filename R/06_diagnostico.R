# -----------------------------------------------------------------------------
# 06_diagnostico.R
# Raices, residuos, Ljung-Box y deteccion exploratoria de atipicos.
# -----------------------------------------------------------------------------

#' Revisar raices de los polinomios AR y MA del modelo SARIMA
#' @param modelo Modelo estimado con forecast::Arima.
#' @return Lista con las raices y el modulo de cada una.
raices_modelo <- function(modelo) {
  cf <- stats::coef(modelo)
  arma <- modelo$arma
  if (is.null(arma) || length(arma) < 7L) {
    stop("El objeto no contiene la estructura ARIMA esperada.", call. = FALSE)
  }
  p <- arma[1]; q <- arma[2]; P <- arma[3]; Q <- arma[4]; s <- arma[5]

  construir <- function(prefijo, n, rezago, signo) {
    if (n == 0L) return(1)
    co <- vapply(seq_len(n), function(i) {
      nm <- paste0(prefijo, i)
      if (nm %in% names(cf)) unname(cf[nm]) else 0
    }, numeric(1))
    pol <- numeric(rezago * n + 1L)
    pol[1] <- 1
    pol[1L + rezago * seq_len(n)] <- signo * co
    pol
  }
  multiplicar <- function(a, b) as.numeric(convolve(a, rev(b), type = "open"))

  pol_ar <- multiplicar(construir("ar", p, 1, -1),
                        construir("sar", P, s, -1))
  pol_ma <- multiplicar(construir("ma", q, 1, 1),
                        construir("sma", Q, s, 1))
  roots_ar <- if (length(pol_ar) > 1L) polyroot(pol_ar) else complex(0)
  roots_ma <- if (length(pol_ma) > 1L) polyroot(pol_ma) else complex(0)
  mod_ar <- Mod(roots_ar)
  mod_ma <- Mod(roots_ma)

  list(
    raices_AR = roots_ar,
    raices_MA = roots_ma,
    modulos_AR = mod_ar,
    modulos_MA = mod_ma,
    modulo_minimo_AR = if (length(mod_ar)) min(mod_ar) else Inf,
    modulo_minimo_MA = if (length(mod_ma)) min(mod_ma) else Inf,
    estacionario = if (length(mod_ar)) all(mod_ar > 1) else TRUE,
    invertible = if (length(mod_ma)) all(mod_ma > 1) else TRUE
  )
}

#' Pruebas Ljung-Box para varios rezagos
#' @param modelo Modelo ARIMA ajustado.
#' @param rezagos Rezagos a evaluar; por defecto 2 y 4 ciclos.
#' @return Tabla con Q, grados de libertad y valores p.
ljung_box <- function(modelo, rezagos = c(14, 28)) {
  e <- as.numeric(stats::na.omit(stats::residuals(modelo)))
  arma <- modelo$arma
  m <- sum(arma[1:4])
  rezagos <- sort(unique(as.integer(rezagos)))
  rezagos <- rezagos[rezagos > m & rezagos < length(e)]
  if (length(rezagos) == 0L) {
    stop("No hay rezagos validos mayores al numero de parametros ARMA.",
         call. = FALSE)
  }
  resultados <- lapply(rezagos, function(k) {
    prueba <- stats::Box.test(e, lag = k, type = "Ljung-Box", fitdf = m)
    data.frame(
      rezago = k,
      parametros_ARMA = m,
      grados_libertad = k - m,
      Q = unname(prueba$statistic),
      valor_p = prueba$p.value,
      no_rechaza_ruido_blanco = prueba$p.value >= 0.05
    )
  })
  do.call(rbind, resultados)
}

#' Detectar candidatos a atipicos IO, AO, LS y TC
#'
#' Implementa estadisticos de intervencion sobre los residuos, con escala robusta
#' 1.483*MAD y umbral 3.5. Es una deteccion exploratoria: cada candidato requiere
#' contraste sustantivo antes de incorporarlo como regresor.
#'
#' @param modelo Modelo SARIMA estimado.
#' @param fechas Fechas alineadas con la serie.
#' @param periodo Periodo estacional.
#' @param delta Parametro de decaimiento para el cambio transitorio.
#' @param umbral Umbral de deteccion para el maximo estadistico absoluto.
#' @return Lista con escala, candidatos detectados y los diez mayores estadisticos.
detectar_atipicos <- function(modelo, fechas,
                              periodo = NULL,
                              delta = 0.7, umbral = 3.5) {
  cf <- stats::coef(modelo)
  arma <- modelo$arma
  if (is.null(arma) || length(arma) < 7L) {
    stop("El objeto no contiene la estructura ARIMA esperada.", call. = FALSE)
  }
  p <- arma[1]; q <- arma[2]; P <- arma[3]; Q <- arma[4]
  d <- arma[6]; D <- arma[7]
  if (is.null(periodo)) periodo <- arma[5]
  s <- as.integer(periodo)
  if (length(s) != 1L || is.na(s) || s < 2L) {
    stop("No se pudo determinar un periodo estacional valido.", call. = FALSE)
  }

  coefs <- function(prefijo, n) {
    if (n == 0L) return(numeric(0))
    vapply(seq_len(n), function(i) {
      nm <- paste0(prefijo, i)
      if (nm %in% names(cf)) unname(cf[nm]) else 0
    }, numeric(1))
  }
  polinomio <- function(co, rezago, signo) {
    v <- numeric(rezago * length(co) + 1L)
    v[1] <- 1
    if (length(co)) v[1 + rezago * seq_along(co)] <- signo * co
    v
  }
  mult <- function(a, b) as.numeric(convolve(a, rev(b), type = "open"))

  numerador <- mult(polinomio(coefs("ar", p), 1, -1),
                    polinomio(coefs("sar", P), s, -1))
  if (d > 0) for (i in seq_len(d)) numerador <- mult(numerador, c(1, -1))
  if (D > 0) {
    for (i in seq_len(D)) numerador <- mult(numerador, c(1, rep(0, s - 1), -1))
  }
  denominador <- mult(polinomio(coefs("ma", q), 1, 1),
                      polinomio(coefs("sma", Q), s, 1))

  e <- as.numeric(stats::residuals(modelo))
  N <- length(e)
  fechas <- as.Date(fechas)
  if (length(fechas) != N) {
    stop("'fechas' debe tener la misma longitud que los residuos.", call. = FALSE)
  }
  inicio <- max(1L, length(numerador))
  indices <- which(is.finite(e) & seq_len(N) >= inicio)
  if (length(indices) < 10L) {
    stop("Hay muy pocos residuos finitos para detectar atipicos.",
         call. = FALSE)
  }
  sigma <- 1.483 * stats::mad(e[indices], constant = 1, na.rm = TRUE)
  if (!is.finite(sigma) || sigma <= 0) {
    stop("No fue posible estimar una escala robusta positiva.", call. = FALSE)
  }

  aplicar_pi <- function(u) {
    v <- stats::filter(u, numerador, method = "convolution", sides = 1)
    v[is.na(v)] <- 0
    if (length(denominador) > 1L) {
      v <- stats::filter(v, -denominador[-1], method = "recursive")
    }
    v <- as.numeric(v)
    v[!is.finite(v)] <- 0
    v
  }

  filas <- lapply(indices, function(T) {
    impulso <- numeric(N)
    impulso[T] <- 1
    x_ao <- aplicar_pi(impulso)
    x_ls <- aplicar_pi(cumsum(impulso))
    x_tc <- aplicar_pi(as.numeric(stats::filter(impulso, delta,
                                                  method = "recursive")))
    lambda <- c(IO = e[T] / sigma)
    candidatos <- list(AO = x_ao, LS = x_ls, TC = x_tc)
    for (tipo in names(candidatos)) {
      x <- candidatos[[tipo]][indices]
      denom <- sqrt(sum(x^2))
      lambda[tipo] <- if (denom > 0) sum(e[indices] * x) / denom / sigma else 0
    }
    data.frame(
      indice = T, fecha = fechas[T],
      IO = lambda["IO"], AO = lambda["AO"],
      LS = lambda["LS"], TC = lambda["TC"],
      stringsAsFactors = FALSE
    )
  })
  tabla <- do.call(rbind, filas)
  tipos <- c("IO", "AO", "LS", "TC")
  tabla$max_abs <- apply(abs(tabla[, tipos, drop = FALSE]), 1, max)
  tabla$tipo <- tipos[max.col(abs(as.matrix(tabla[, tipos, drop = FALSE])),
                              ties.method = "first")]
  tabla <- tabla[order(-tabla$max_abs), , drop = FALSE]
  rownames(tabla) <- NULL
  list(
    sigma = sigma,
    umbral = umbral,
    atipicos = tabla[tabla$max_abs > umbral, , drop = FALSE],
    mayores = head(tabla, 10),
    todos = tabla
  )
}
