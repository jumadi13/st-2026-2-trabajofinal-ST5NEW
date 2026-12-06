# -----------------------------------------------------------------------------
# 06_diagnostico.R
# Validacion de candidatos y deteccion de atipicos con orden ARIMA fijo.
# -----------------------------------------------------------------------------

#' Revisar raices de los polinomios AR y MA del modelo SARIMA
#' @param modelo Modelo estimado con forecast::Arima o stats::arima.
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

#' Obtener residuos diagnosticos excluyendo valores iniciales de diferencias
#' @param modelo Modelo ARIMA ajustado.
#' @return Vector de residuos finitos posteriores al calentamiento.
residuos_diagnostico <- function(modelo) {
  e <- as.numeric(stats::residuals(modelo))
  arma <- modelo$arma
  if (!is.null(arma) && length(arma) >= 7L) {
    calentamiento <- as.integer(arma[6] + arma[5] * arma[7])
    if (calentamiento > 0L && length(e) > calentamiento) {
      e <- e[seq.int(calentamiento + 1L, length(e))]
    }
  }
  e[is.finite(e)]
}

#' Pruebas Ljung-Box en multiplos del periodo estacional
#' @param modelo Modelo ARIMA ajustado.
#' @param rezagos Rezagos; por defecto s, 2s y 3s.
#' @return Tabla con Q, grados de libertad y valores p.
ljung_box <- function(modelo, rezagos = NULL) {
  e <- residuos_diagnostico(modelo)
  arma <- modelo$arma
  if (is.null(arma) || length(arma) < 7L) {
    stop("El modelo no contiene informacion de orden ARIMA.", call. = FALSE)
  }
  m <- sum(arma[1:4])
  s <- as.integer(arma[5])
  if (is.null(rezagos)) rezagos <- s * 1:3
  rezagos <- sort(unique(as.integer(rezagos)))
  rezagos <- rezagos[!is.na(rezagos) & rezagos > m & rezagos < length(e)]
  if (!length(rezagos)) {
    return(data.frame(
      rezago = integer(), parametros_ARMA = integer(), grados_libertad = integer(),
      Q = numeric(), valor_p = numeric(), no_rechaza_ruido_blanco = logical(),
      stringsAsFactors = FALSE
    ))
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

#' Tabla de estimaciones, errores estandar y significancia aproximada
#' @param modelo Modelo estimado.
#' @return Data frame de parametros.
tabla_parametros_modelo <- function(modelo) {
  coeficientes <- stats::coef(modelo)
  matriz_vcov <- tryCatch(stats::vcov(modelo), error = function(e) NULL)
  if (is.null(matriz_vcov)) {
    errores <- rep(NA_real_, length(coeficientes))
  } else {
    varianzas <- diag(matriz_vcov)
    errores <- ifelse(varianzas >= 0, sqrt(varianzas), NA_real_)
    errores[!is.finite(errores)] <- NA_real_
    nombres <- names(coeficientes)
    if (!is.null(names(errores))) errores <- errores[nombres]
  }
  z <- as.numeric(coeficientes) / as.numeric(errores)
  tabla <- data.frame(
    parametro = names(coeficientes),
    estimacion = as.numeric(coeficientes),
    error_estandar = as.numeric(errores),
    estadistico = z,
    valor_p_aprox = 2 * stats::pnorm(-abs(z)),
    stringsAsFactors = FALSE
  )
  tabla$componente_dinamico <- grepl("^(ar|ma|sar|sma)[0-9]+$", tabla$parametro)
  tabla$significativo_5 <- is.finite(tabla$valor_p_aprox) & tabla$valor_p_aprox < 0.05
  tabla
}

#' Contrastar normalidad por asimetria, curtosis y Jarque-Bera
#' @param residuos Residuos del modelo.
#' @return Lista con resumen descriptivo y contraste Jarque-Bera.
diagnostico_normalidad <- function(residuos) {
  e <- as.numeric(residuos)
  e <- e[is.finite(e)]
  n <- length(e)
  if (n < 8L) {
    return(data.frame(n = n, asimetria = NA_real_, curtosis = NA_real_,
                      exceso_curtosis = NA_real_, JB = NA_real_,
                      grados_libertad = 2L, valor_p = NA_real_,
                      no_rechaza_normalidad = NA,
                      stringsAsFactors = FALSE))
  }
  centrados <- e - mean(e)
  segundo <- mean(centrados^2)
  if (!is.finite(segundo) || segundo <= 0) {
    return(data.frame(n = n, asimetria = NA_real_, curtosis = NA_real_,
                      exceso_curtosis = NA_real_, JB = NA_real_,
                      grados_libertad = 2L, valor_p = NA_real_,
                      no_rechaza_normalidad = NA,
                      stringsAsFactors = FALSE))
  }
  asimetria <- mean(centrados^3) / segundo^(3 / 2)
  curtosis <- mean(centrados^4) / segundo^2
  jb <- n / 6 * (asimetria^2 + (curtosis - 3)^2 / 4)
  valor_p <- stats::pchisq(jb, df = 2, lower.tail = FALSE)
  data.frame(
    n = n, asimetria = asimetria, curtosis = curtosis,
    exceso_curtosis = curtosis - 3, JB = jb, grados_libertad = 2L,
    valor_p = valor_p, no_rechaza_normalidad = valor_p >= 0.05,
    stringsAsFactors = FALSE
  )
}

#' Aplicar los cuatro bloques de validacion de la clase 20
#'
#' 1) raices AR/MA; 2) significancia de parametros; 3) ACF y Ljung-Box; y
#' 4) asimetria, curtosis y Jarque-Bera. El sobreajuste se conserva aparte.
#'
#' @param modelo Modelo ARIMA ajustado.
#' @param periodo Periodo estacional.
#' @param alpha Nivel de significancia.
#' @return Lista con tablas y resumen de los cuatro bloques.
diagnosticar_modelo <- function(modelo, periodo = NULL, alpha = 0.05) {
  if (is.null(periodo)) periodo <- modelo$arma[5]
  e <- residuos_diagnostico(modelo)
  raices <- raices_modelo(modelo)
  parametros <- tabla_parametros_modelo(modelo)
  parametros_ok <- if (!nrow(parametros)) TRUE else
    all(parametros$significativo_5, na.rm = FALSE)
  qlb <- ljung_box(modelo, rezagos = as.integer(periodo) * 1:3)
  acf_residuos <- if (length(e) > 2L) {
    resumen_acf_pacf(e, seq_len(min(3L * as.integer(periodo), length(e) - 1L)))
  } else data.frame()
  normalidad <- diagnostico_normalidad(e)
  qlb_ok <- nrow(qlb) > 0L && all(qlb$valor_p >= alpha)
  normalidad_ok <- isTRUE(normalidad$valor_p[1] >= alpha)
  n_picos_acf <- if (nrow(acf_residuos)) {
    sum(acf_residuos$ACF_significativa, na.rm = TRUE)
  } else NA_integer_
  n_picos_pacf <- if (nrow(acf_residuos)) {
    sum(acf_residuos$PACF_significativa, na.rm = TRUE)
  } else NA_integer_

  resumen <- data.frame(
    bloque = c("Raices AR/MA", "Significancia de parametros",
               "ACF y Ljung-Box", "Normalidad"),
    estadistico = c(
      paste0("AR: ", raices$estacionario, "; MA: ", raices$invertible),
      if (!nrow(parametros)) "Sin coeficientes estimados" else
        paste0(sum(parametros$significativo_5, na.rm = TRUE), "/", nrow(parametros),
               " coeficientes con |t| aprox. > 1,96"),
      if (!nrow(qlb)) "Sin rezagos validos para Ljung-Box" else
        paste0("p minimo = ", format(min(qlb$valor_p), digits = 4),
               "; picos ACF = ", n_picos_acf,
               "; picos PACF = ", n_picos_pacf),
      paste0("Asimetria = ", format(normalidad$asimetria[1], digits = 4),
             "; curtosis = ", format(normalidad$curtosis[1], digits = 4),
             "; Jarque-Bera p = ", format(normalidad$valor_p[1], digits = 4))
    ),
    cumple = c(
      isTRUE(raices$estacionario) && isTRUE(raices$invertible),
      parametros_ok,
      qlb_ok,
      normalidad_ok
    ),
    stringsAsFactors = FALSE
  )

  list(
    raices = raices,
    parametros = parametros,
    acf_residuos = acf_residuos,
    ljung_box = qlb,
    normalidad = normalidad,
    resumen = resumen,
    residuos = e,
    alpha = alpha,
    n_picos_acf = n_picos_acf,
    n_picos_pacf = n_picos_pacf
  )
}

#' Detectar AO, IO, LS y TC con orden ARIMA fijo
#'
#' Se aplica Chen-Liu mediante tsoutliers::tso(), pero el orden SARIMA se toma
#' del modelo recibido y se conserva durante todas las iteraciones internas.
#' Si el ajuste fijo falla, se detiene con el error: nunca se llama auto.arima
#' ni se vuelve a explorar una rejilla de modelos.
#'
#' @param modelo Modelo SARIMA cuyo orden debe mantenerse.
#' @param serie Serie transformada en niveles.
#' @param fechas Fechas alineadas con la serie.
#' @param xreg_intervencion Regresores de eventos conocidos.
#' @param periodo Periodo estacional.
#' @param delta Parametro de cambio temporal (TC).
#' @param umbral Valor critico para los estadisticos de deteccion.
#' @param maxit Maximo de rondas completas sobre la serie.
#' @param maxit.iloop Iteraciones de localizacion dentro de una ronda.
#' @param maxit.oloop Iteraciones de reestimacion dentro de una ronda.
#' @param logfile Archivo opcional con el registro de deteccion.
#' @return Lista con atipicos, ajuste conjunto y serie ajustada.
detectar_atipicos <- function(modelo, serie, fechas, xreg_intervencion = NULL,
                              periodo = NULL, delta = 0.7,
                              umbral = 3.5, maxit = 1L,
                              maxit.iloop = 4L, maxit.oloop = 4L,
                              logfile = NULL) {
  if (!requireNamespace("tsoutliers", quietly = TRUE)) {
    stop("Instale el paquete 'tsoutliers' para la deteccion iterativa de atipicos.",
         call. = FALSE)
  }
  arma <- modelo$arma
  if (is.null(arma) || length(arma) < 7L) {
    stop("El modelo no contiene la estructura ARIMA esperada.", call. = FALSE)
  }
  if (is.null(periodo)) periodo <- arma[5]
  s <- as.integer(periodo)
  if (length(s) != 1L || is.na(s) || s < 2L) {
    stop("No se pudo determinar un periodo estacional valido.", call. = FALSE)
  }

  y <- stats::ts(as.numeric(serie), frequency = s)
  fechas <- as.Date(fechas)
  if (length(y) != length(fechas)) {
    stop("'serie' y 'fechas' deben tener la misma longitud.", call. = FALSE)
  }
  if (!is.null(xreg_intervencion)) {
    xreg_intervencion <- as.matrix(xreg_intervencion)
    if (nrow(xreg_intervencion) != length(y)) {
      stop("'xreg_intervencion' debe tener una fila por observacion.",
           call. = FALSE)
    }
    storage.mode(xreg_intervencion) <- "double"
    if (is.null(colnames(xreg_intervencion)) ||
        any(!nzchar(colnames(xreg_intervencion)))) {
      colnames(xreg_intervencion) <- paste0("xreg", seq_len(ncol(xreg_intervencion)))
    }
    xreg_intervencion <- stats::ts(
      xreg_intervencion, start = stats::start(y), frequency = s
    )
  }

  orden <- as.integer(c(arma[1], arma[6], arma[2]))
  orden_estacional <- as.integer(c(arma[3], arma[7], arma[4]))
  validar_entero <- function(valor, nombre) {
    if (length(valor) != 1L || is.na(valor) || !is.finite(valor) ||
        valor < 1L || valor != as.integer(valor)) {
      stop("'", nombre, "' debe ser un entero positivo.", call. = FALSE)
    }
    as.integer(valor)
  }
  maxit <- validar_entero(maxit, "maxit")
  maxit.iloop <- validar_entero(maxit.iloop, "maxit.iloop")
  maxit.oloop <- validar_entero(maxit.oloop, "maxit.oloop")
  if (length(umbral) != 1L || !is.finite(umbral) || umbral <= 0) {
    stop("'umbral' debe ser positivo y finito.", call. = FALSE)
  }
  if (length(delta) != 1L || !is.finite(delta) || delta <= 0 || delta >= 1) {
    stop("'delta' debe estar estrictamente entre 0 y 1.", call. = FALSE)
  }

  if (!is.null(logfile)) {
    carpeta_log <- dirname(logfile)
    if (!dir.exists(carpeta_log)) {
      dir.create(carpeta_log, recursive = TRUE, showWarnings = FALSE)
    }
    logfile <- normalizePath(logfile, winslash = "/", mustWork = FALSE)
  }

  args_modelo <- list(
    order = orden,
    seasonal = list(order = orden_estacional, period = s),
    method = "ML",
    include.mean = FALSE,
    optim.control = list(maxit = 1000L, reltol = 1e-8)
  )

  message("Atipicos: Chen-Liu con orden SARIMA fijo ",
          sprintf("(%d,%d,%d)(%d,%d,%d)[%d].", orden[1], orden[2], orden[3],
                  orden_estacional[1], orden_estacional[2], orden_estacional[3], s))
  inicio <- proc.time()[["elapsed"]]
  ajuste_tso <- tryCatch(
    tsoutliers::tso(
      y = y,
      xreg = xreg_intervencion,
      cval = umbral,
      discard.cval = umbral,
      delta = delta,
      types = c("AO", "IO", "LS", "TC"),
      maxit = maxit,
      maxit.iloop = maxit.iloop,
      maxit.oloop = maxit.oloop,
      cval.reduce = 0,
      discard.method = "bottom-up",
      tsmethod = "arima",
      args.tsmethod = args_modelo,
      logfile = logfile,
      check.rank = TRUE
    ),
    error = function(e) {
      stop(paste0(
        "La deteccion no pudo estimar el ARIMA con orden fijo. No se ejecutara ",
        "auto.arima ni una nueva busqueda de modelos. Orden regular = (",
        paste(orden, collapse = ","), "); orden estacional = (",
        paste(orden_estacional, collapse = ","), "). Error: ",
        conditionMessage(e)
      ), call. = FALSE)
    }
  )
  tiempo <- proc.time()[["elapsed"]] - inicio

  outliers <- ajuste_tso$outliers
  if (!is.null(outliers) && NROW(outliers) > 0L) {
    tabla <- as.data.frame(outliers, stringsAsFactors = FALSE)
    tabla$ind <- as.integer(as.character(tabla$ind))
    if (anyNA(tabla$ind) || any(tabla$ind < 1L | tabla$ind > length(fechas))) {
      stop("El detector devolvio indices de atipicos fuera del calendario.",
           call. = FALSE)
    }
    tabla$fecha <- fechas[tabla$ind]
    tabla <- tabla[, c("fecha", "type", "ind", "coefhat", "tstat"), drop = FALSE]
    names(tabla) <- c("fecha", "tipo", "indice", "efecto_estimado", "estadistico")
    tabla <- tabla[order(tabla$fecha), , drop = FALSE]
    rownames(tabla) <- NULL
  } else {
    tabla <- data.frame(
      fecha = as.Date(character()), tipo = character(), indice = integer(),
      efecto_estimado = numeric(), estadistico = numeric(),
      stringsAsFactors = FALSE
    )
  }

  modelo_ajustado <- if (!is.null(ajuste_tso$fit)) ajuste_tso$fit else modelo
  serie_ajustada <- if (!is.null(ajuste_tso$yadj)) {
    as.numeric(ajuste_tso$yadj)
  } else {
    as.numeric(y)
  }

  message("Atipicos: terminado en ", format(round(tiempo / 60, 2), nsmall = 2),
          " minutos; observaciones retenidas: ", nrow(tabla), ".")
  if (!is.null(logfile)) message("Atipicos: registro en ", logfile)

  list(
    tabla = tabla,
    ajuste = ajuste_tso,
    modelo_ajustado = modelo_ajustado,
    serie = y,
    serie_ajustada = stats::ts(serie_ajustada, frequency = s,
                              start = stats::start(y)),
    efecto_atipicos = ajuste_tso$effects,
    umbral = umbral,
    maxit = maxit,
    maxit_iloop = maxit.iloop,
    maxit_oloop = maxit.oloop,
    tiempo_segundos = tiempo,
    archivo_log = logfile,
    delta = delta,
    tipos_evaluados = c("AO", "IO", "LS", "TC"),
    procedimiento = "Chen-Liu; estimacion conjunta y orden ARIMA fijo",
    metodo_estimacion = "ARIMA de orden fijo; maxima verosimilitud; sin auto.arima",
    orden_modelo_atipicos = as.integer(forecast::arimaorder(modelo_ajustado))
  )
}
