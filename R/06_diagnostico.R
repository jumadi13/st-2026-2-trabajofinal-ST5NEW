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


#' Alinear los residuos usados en el diagnostico con valores ajustados y fechas
#'
#' La clave es reproducir exactamente la seleccion aplicada por
#' residuos_diagnostico(): primero se eliminan las primeras d + sD posiciones
#' del vector devuelto por residuals(); despues se eliminan los no finitos.
#' La version anterior solo eliminaba no finitos y por eso comparaba un
#' residuo adicional con el vector guardado en el diagnostico.
#'
#' La fecha de cada residuo se obtiene del indice ts original cuando existe.
#' Para vectores sin clase ts solo se acepta una longitud que permita asignar
#' posiciones sin ambiguedad: n observaciones o n - (d + sD).
#'
#' @param modelo Ajuste forecast::Arima o stats::arima.
#' @param serie_referencia Serie original usada en la estimacion.
#' @param fechas Fechas originales, una por observacion.
#' @param residuos_diagnostico Vector guardado por diagnosticar_modelo().
#' @param tolerancia Tolerancia numerica de comparacion.
#' @return Data frame con indice, fecha, residuo y valor ajustado.
alinear_residuos_ajustados <- function(modelo, serie_referencia, fechas,
                                       residuos_diagnostico = NULL,
                                       tolerancia = 1e-8) {
  fechas <- as.Date(fechas)
  n <- length(serie_referencia)
  if (length(fechas) != n || anyNA(fechas) || anyDuplicated(fechas)) {
    stop("'fechas' debe contener una fecha valida y unica por observacion.",
         call. = FALSE)
  }
  if (n > 1L && any(diff(fechas) <= 0)) {
    stop("'fechas' debe estar ordenado cronologicamente.", call. = FALSE)
  }

  frecuencia_base <- if (stats::is.ts(serie_referencia)) {
    stats::frequency(serie_referencia)
  } else 1
  tiempos_base <- if (stats::is.ts(serie_referencia)) {
    as.numeric(stats::time(serie_referencia))
  } else seq_len(n)
  clave_base <- round(tiempos_base * frecuencia_base, 8)

  arma <- modelo$arma
  if (is.null(arma) || length(arma) < 7L) {
    stop("El objeto no contiene los ordenes ARIMA necesarios para determinar el calentamiento.",
         call. = FALSE)
  }
  calentamiento <- as.integer(arma[6] + arma[5] * arma[7])
  if (!is.finite(calentamiento) || calentamiento < 0L) {
    stop("El calentamiento d + sD del modelo no es valido.", call. = FALSE)
  }

  obtener_indices <- function(x, etiqueta) {
    if (stats::is.ts(x)) {
      frecuencia_x <- stats::frequency(x)
      if (!isTRUE(all.equal(as.numeric(frecuencia_x),
                            as.numeric(frecuencia_base), tolerance = 1e-10))) {
        stop("La frecuencia temporal de ", etiqueta,
             " no coincide con la serie original.", call. = FALSE)
      }
      clave_x <- round(as.numeric(stats::time(x)) * frecuencia_base, 8)
      indices <- match(clave_x, clave_base)
      if (anyNA(indices)) {
        stop("No fue posible mapear todos los tiempos de ", etiqueta,
             " al calendario original.", call. = FALSE)
      }
    } else if (length(x) == n) {
      indices <- seq_len(n)
    } else if (calentamiento > 0L && length(x) == n - calentamiento) {
      # Solo se permite este caso porque el vector ha perdido exactamente las
      # posiciones iniciales del modelo y no contiene un indice ts propio.
      indices <- seq.int(calentamiento + 1L, n)
    } else {
      stop("No se puede verificar la alineacion de ", etiqueta,
           ": longitud ", length(x), "; longitud de la serie ", n,
           "; calentamiento d+sD = ", calentamiento,
           ". No se inferiran fechas mediante recortes por cola.",
           call. = FALSE)
    }
    if (anyDuplicated(indices)) {
      stop("El indice temporal de ", etiqueta, " contiene duplicados.",
           call. = FALSE)
    }
    as.integer(indices)
  }

  # Reproducir la seleccion exacta de residuos_diagnostico(). Es importante
  # recortar por posicion ANTES de filtrar NA/Inf, igual que en esa funcion.
  residuos_obj <- stats::residuals(modelo)
  residuos_raw <- as.numeric(residuos_obj)
  indices_residuos_raw <- obtener_indices(residuos_obj, "los residuos del modelo")

  posiciones <- seq_along(residuos_raw)
  if (calentamiento > 0L && length(residuos_raw) > calentamiento) {
    posiciones <- seq.int(calentamiento + 1L, length(residuos_raw))
  }
  posiciones <- posiciones[is.finite(residuos_raw[posiciones])]
  residuos <- residuos_raw[posiciones]
  indices_residuos <- indices_residuos_raw[posiciones]

  if (!is.null(residuos_diagnostico)) {
    esperados <- as.numeric(residuos_diagnostico)
    esperados <- esperados[is.finite(esperados)]
    coincide <- length(esperados) == length(residuos) &&
      isTRUE(all.equal(unname(residuos), unname(esperados),
                       tolerance = tolerancia, check.attributes = FALSE))
    if (!coincide) {
      diferencia <- if (length(esperados) == length(residuos) &&
                        length(residuos) > 0L) {
        max(abs(residuos - esperados), na.rm = TRUE)
      } else NA_real_
      stop(sprintf(
        paste0("Los residuos seleccionados para alinear no coinciden con los " ,
               "residuos guardados. residuals(modelo)=%d; calentamiento=%d; " ,
               "residuos reconstruidos=%d; residuos guardados=%d; " ,
               "diferencia maxima=%s. Se detiene la exportacion."),
        length(residuos_raw), calentamiento, length(residuos),
        length(esperados),
        if (is.finite(diferencia)) format(diferencia, scientific = TRUE) else "no calculable"
      ), call. = FALSE)
    }
  }

  ajustados_obj <- stats::fitted(modelo)
  ajustados_raw <- as.numeric(ajustados_obj)
  indices_ajustados <- obtener_indices(ajustados_obj, "los valores ajustados")
  posiciones_ajustados <- match(indices_residuos, indices_ajustados)
  if (anyNA(posiciones_ajustados)) {
    faltantes <- indices_residuos[is.na(posiciones_ajustados)]
    stop("No existen valores ajustados para todos los residuos diagnosticos. Indices sin ajuste: ",
         paste(head(faltantes, 10L), collapse = ", "), call. = FALSE)
  }
  valores_ajustados <- ajustados_raw[posiciones_ajustados]
  if (any(!is.finite(valores_ajustados))) {
    stop("Hay valores ajustados no finitos en fechas que tienen residuos diagnosticos.",
         call. = FALSE)
  }

  if (length(indices_residuos) != length(residuos) ||
      any(indices_residuos < 1L | indices_residuos > n)) {
    stop("La alineacion produjo indices invalidos.", call. = FALSE)
  }

  data.frame(
    indice = indices_residuos,
    fecha = fechas[indices_residuos],
    residuo = residuos,
    valor_ajustado = valores_ajustados,
    stringsAsFactors = FALSE
  )
}

#' Convertir las raices AR y MA a una tabla exportable
#'
#' @param raices Salida de raices_modelo().
#' @return Tabla con la parte real, imaginaria, modulo y admisibilidad.
tabla_raices_diagnostico <- function(raices) {
  construir <- function(componente, valores, modulos, criterio) {
    if (!length(valores)) return(NULL)
    data.frame(
      componente = componente,
      numero = seq_along(valores),
      parte_real = Re(valores),
      parte_imaginaria = Im(valores),
      modulo = as.numeric(modulos),
      modulo_mayor_uno = as.numeric(modulos) > 1,
      criterio = criterio,
      stringsAsFactors = FALSE
    )
  }
  partes <- list(
    construir("AR", raices$raices_AR, raices$modulos_AR, "Estacionariedad"),
    construir("MA", raices$raices_MA, raices$modulos_MA, "Invertibilidad")
  )
  partes <- Filter(Negate(is.null), partes)
  if (!length(partes)) {
    return(data.frame(
      componente = character(), numero = integer(), parte_real = numeric(),
      parte_imaginaria = numeric(), modulo = numeric(),
      modulo_mayor_uno = logical(), criterio = character(),
      stringsAsFactors = FALSE
    ))
  }
  do.call(rbind, partes)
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

#' Ejecutar Chen-Liu con control de rango sobre la matriz completa
#'
#' Separa las dos etapas de tsoutliers: primero localiza candidatos con el
#' orden ARIMA fijo; después elimina candidatos redundantes comprobando el
#' rango de [xreg fijo, regresores de atípicos] tras aplicar las diferencias
#' regulares y estacionales del modelo, antes del ajuste en-masse. La
#' comprobación incluye explícitamente los regresores de calendario.
#'
#' @return Objeto compatible con la salida principal de tsoutliers::tso.
ajustar_tso_rango_completo <- function(y, xreg = NULL, cval = 3.5,
                                       delta = 0.7, types = c("AO", "IO", "LS", "TC"),
                                       maxit = 1L, maxit.iloop = 4L,
                                       maxit.oloop = 4L,
                                       args.tsmethod = list(), logfile = NULL) {
  if (!requireNamespace("tsoutliers", quietly = TRUE)) {
    stop("Instale 'tsoutliers' para ejecutar la detección Chen-Liu.", call. = FALSE)
  }
  if (as.integer(maxit) != 1L) {
    stop("El control de rango completo está implementado para maxit = 1; no se continuará con una iteración distinta sin adaptar y validar su ciclo.", call. = FALSE)
  }
  n <- length(y)

  # Tabla compacta para los registros: no imprimir el objeto arima completo,
  # porque su llamada puede incluir la serie y la matriz xreg enteras.
  tabla_resumen_ajuste <- function(fit) {
    beta <- stats::coef(fit)
    se <- rep(NA_real_, length(beta))
    vc <- fit$var.coef
    mascara <- fit$mask
    if (!is.null(dim(vc)) && nrow(vc) == ncol(vc)) {
      if (!is.null(mascara) && length(mascara) == length(beta)) {
        indices_libres <- which(as.logical(mascara))
      } else if (nrow(vc) == length(beta)) {
        indices_libres <- seq_along(beta)
      } else {
        indices_libres <- integer(0)
      }
      if (length(indices_libres) == nrow(vc)) {
        se[indices_libres] <- sqrt(diag(vc))
      }
    }
    data.frame(
      parametro = if (is.null(names(beta))) paste0("beta", seq_along(beta)) else names(beta),
      estimacion = as.numeric(beta),
      error_estandar = se,
      estadistico = as.numeric(beta) / se,
      stringsAsFactors = FALSE
    )
  }

  if (!is.null(xreg)) {
    xreg <- as.matrix(xreg)
    if (nrow(xreg) != n) stop("xreg debe tener una fila por observación.", call. = FALSE)
    storage.mode(xreg) <- "double"
    if (is.null(colnames(xreg))) colnames(xreg) <- paste0("xreg", seq_len(ncol(xreg)))
  }

  args_fit <- c(list(x = y, xreg = xreg), args.tsmethod)
  fit0 <- do.call(stats::arima, args_fit)

  # IMPORTANTE: al ajustar con do.call(stats::arima, ...), algunas versiones
  # de R guardan en fit0$call[[1]] el propio objeto funcion (closure), en vez
  # del simbolo `arima`. tsoutliers::discard.outliers() espera una llamada cuyo
  # primer elemento pueda convertirse a caracter para identificar el metodo;
  # internamente ejecuta as.character(tsmethod.call[[1]]). Si recibe la
  # funcion como objeto, produce: "cannot coerce type 'closure' to vector of
  # type 'character'". Normalizamos la cabeza de la llamada al simbolo arima,
  # que es la representacion que espera tsoutliers para el metodo fijo.
  if (is.null(fit0$call) || !is.call(fit0$call)) {
    stop("El ajuste ARIMA inicial no contiene una llamada valida.", call. = FALSE)
  }
  fit0$call[[1L]] <- as.name("arima")
  if (!identical(as.character(fit0$call[[1L]]), "arima")) {
    stop("No se pudo normalizar la llamada guardada del ajuste como arima.",
         call. = FALSE)
  }

  # Fijar explícitamente xreg en la llamada guardada: discard.outliers()
  # reutiliza fit$call para reestimar con los efectos candidatos añadidos.
  fit0$call$xreg <- xreg
  if (!is.null(logfile)) {
    cat("Metodo guardado para tsoutliers: ",
        as.character(fit0$call[[1L]]), " (orden fijo; sin auto.arima)\n",
        file = logfile, append = TRUE, sep = "")
  }
  if (!is.null(logfile)) {
    cat("\nResumen del ajuste base para Chen-Liu (orden fijo):\n",
        file = logfile, append = TRUE)
    capture.output(print(tabla_resumen_ajuste(fit0), row.names = FALSE),
                   file = logfile, append = TRUE)
    cat("sigma2 = ", signif(fit0$sigma2, 8), "; logLik = ",
        signif(as.numeric(stats::logLik(fit0)), 8), "\n",
        file = logfile, append = TRUE, sep = "")
  }

  stage1 <- tryCatch(
    tsoutliers::locate.outliers.oloop(
      y = y, fit = fit0, types = types, cval = cval,
      maxit.iloop = maxit.iloop, maxit.oloop = maxit.oloop,
      delta = delta, logfile = logfile
    ),
    error = function(e) stop(
      "Fallo en la localizacion inicial de candidatos (locate.outliers.oloop): ",
      conditionMessage(e), call. = FALSE
    )
  )
  candidatos <- as.data.frame(stage1$outliers, stringsAsFactors = FALSE)
  candidatos_localizados <- candidatos
  n_candidatos <- nrow(candidatos)
  descartados_rango <- candidatos[FALSE, , drop = FALSE]

  if (n_candidatos > 0L) {
    # Crear las columnas unitarias exactamente con la parametrización Chen-Liu.
    xreg_atipicos <- tryCatch(
      tsoutliers::outliers.effects(
        mo = candidatos, n = n, weights = FALSE, delta = delta,
        pars = stage1$fit$pars, freq = stats::frequency(y)
      ),
      error = function(e) stop(
        "Fallo al construir los efectos candidatos (outliers.effects): ",
        conditionMessage(e), call. = FALSE
      )
    )
    xreg_atipicos <- as.matrix(xreg_atipicos)
    if (ncol(xreg_atipicos) != n_candidatos) {
      stop("La matriz de regresores de atípicos no coincide con el número de candidatos.", call. = FALSE)
    }
    if (is.null(colnames(xreg_atipicos)) || any(!nzchar(colnames(xreg_atipicos)))) {
      colnames(xreg_atipicos) <- paste0(candidatos$type, candidatos$ind)
    }

    base <- if (is.null(xreg)) matrix(numeric(0), nrow = n, ncol = 0L) else as.matrix(xreg)

    # Recuperar d, D y s del orden ARIMA fijo usado en stats::arima(). El
    # rango debe comprobarse DESPUES de las mismas diferencias que recibe y;
    # hacerlo solo en niveles puede no detectar dependencias en la matriz
    # efectiva de regresores del modelo integrado.
    orden_regular <- args.tsmethod$order
    orden_estacional <- args.tsmethod$seasonal$order
    periodo <- args.tsmethod$seasonal$period
    if (is.null(orden_regular) || length(orden_regular) < 2L ||
        is.null(orden_estacional) || length(orden_estacional) < 2L ||
        is.null(periodo) || length(periodo) != 1L) {
      stop("No fue posible recuperar d, D y s del orden ARIMA para controlar el rango tras diferenciar.",
           call. = FALSE)
    }
    d <- as.integer(orden_regular[2L])
    D <- as.integer(orden_estacional[2L])
    s <- as.integer(periodo)
    if (anyNA(c(d, D, s)) || d < 0L || D < 0L || s < 2L) {
      stop("Los órdenes de diferenciación usados en el control QR no son válidos.",
           call. = FALSE)
    }

    diferenciar_diseno <- function(m) {
      m <- as.matrix(m)
      if (!ncol(m)) {
        n_final <- n - d - s * D
        if (n_final < 1L) stop("La diferenciación deja una matriz sin observaciones.", call. = FALSE)
        return(matrix(numeric(0), nrow = n_final, ncol = 0L))
      }
      salida <- lapply(seq_len(ncol(m)), function(k) {
        v <- as.numeric(m[, k])
        if (D > 0L) v <- diff(v, lag = s, differences = D)
        if (d > 0L) v <- diff(v, differences = d)
        v
      })
      salida <- do.call(cbind, salida)
      if (is.null(dim(salida))) salida <- matrix(salida, ncol = 1L)
      colnames(salida) <- colnames(m)
      salida
    }

    base_dif <- diferenciar_diseno(base)
    candidatos_dif <- diferenciar_diseno(xreg_atipicos)
    if (nrow(base_dif) != nrow(candidatos_dif)) {
      stop("La matriz fija y los efectos candidatos no quedan alineados tras diferenciar.",
           call. = FALSE)
    }
    if (any(!is.finite(base_dif)) || any(!is.finite(candidatos_dif))) {
      stop("La matriz de diseño diferenciada contiene valores no finitos.",
           call. = FALSE)
    }

    # Estandarizar columnas para que la tolerancia QR no dependa de su escala.
    normalizar_columnas <- function(m) {
      if (!ncol(m)) return(m)
      normas <- sqrt(colSums(m^2))
      normas[!is.finite(normas) | normas == 0] <- 1
      sweep(m, 2L, normas, "/")
    }
    base_norm <- normalizar_columnas(base_dif)
    rango_base <- if (ncol(base_norm)) qr(base_norm, tol = 1e-9)$rank else 0L
    if (rango_base < ncol(base_norm)) {
      stop("Los regresores fijos de calendario pierden rango despues de aplicar las diferencias ARIMA; se detiene antes de detectar atípicos.", call. = FALSE)
    }

    candidatos_norm <- normalizar_columnas(candidatos_dif)
    # Priorizar los candidatos con mayor |t|; en empates, índice y tipo estables.
    orden <- order(-abs(as.numeric(candidatos$tstat)),
                   as.integer(candidatos$ind), as.character(candidatos$type))
    retenidos <- integer(0)
    rango_actual <- rango_base
    for (j in orden) {
      # La prueba incremental combina calendario diferenciado, candidatos ya
      # aceptados y el nuevo efecto; así el QR representa la matriz del modelo.
      prueba <- if (length(retenidos)) {
        cbind(base_norm,
              candidatos_norm[, retenidos, drop = FALSE],
              candidatos_norm[, j, drop = FALSE])
      } else {
        cbind(base_norm, candidatos_norm[, j, drop = FALSE])
      }
      rango_nuevo <- qr(prueba, tol = 1e-9)$rank
      if (rango_nuevo > rango_actual) {
        retenidos <- c(retenidos, j)
        rango_actual <- rango_nuevo
      }
    }
    descartados_rango <- candidatos[setdiff(seq_len(n_candidatos), retenidos), , drop = FALSE]
    candidatos <- candidatos[retenidos, , drop = FALSE]
    if (!is.null(logfile)) {
      cat("\nControl de rango completo tras diferencias ARIMA (d=", d,
          ", D=", D, ", s=", s, "): ", n_candidatos,
          " candidatos; ", nrow(candidatos), " retenidos; ",
          nrow(descartados_rango), " descartados por dependencia lineal con la matriz fija/conjunta.\n",
          file = logfile, append = TRUE, sep = "")
      if (nrow(descartados_rango)) {
        cat("Candidatos descartados por rango:\n", file = logfile, append = TRUE)
        capture.output(print(descartados_rango), file = logfile, append = TRUE)
      }
    }
  }

  if (!nrow(candidatos)) {
    return(structure(list(
      outliers = data.frame(type = character(), ind = integer(), time = character(),
                            coefhat = numeric(), tstat = numeric()),
      y = as.numeric(y), yadj = as.numeric(y), fit0 = fit0, fit = fit0,
      effects = NULL, times = NULL, pars = NULL, cval = cval,
      candidatos_localizados = n_candidatos,
      candidatos_localizados_detalle = candidatos_localizados,
      candidatos_retenidos_rango = candidatos,
      candidatos_descartados_rango = descartados_rango
    ), class = "tsoutliers"))
  }

  stage1$outliers <- candidatos
  stage2 <- tryCatch(
    tsoutliers::discard.outliers(
      x = stage1, y = y, cval = cval, method = "en-masse", delta = delta,
      tsmethod.call = fit0$call, fdiff = NULL, logfile = logfile,
      check.rank = FALSE
    ),
    error = function(e) stop(
      "Fallo en el descarte en-masse y reestimacion con orden fijo ",
      "(discard.outliers): ", conditionMessage(e), call. = FALSE
    )
  )

  # CORRECCION: tsoutliers 0.6-10 hace el ciclo en-masse con xreg fijo +
  # atipicos, pero si hubo descartes su refit final usa solo xreg de atipicos.
  # Eso deja fuera los regresores de calendario y sobrescribe coefhat/tstat.
  # Reestimamos explicitamente el conjunto final con ambas matrices.
  if (!is.null(stage2) && !is.null(stage2$xreg) &&
      ncol(as.matrix(stage2$xreg)) > 0L) {
    xreg_atipicos_final <- as.matrix(stage2$xreg)
    out_final <- as.data.frame(stage2$outliers, stringsAsFactors = FALSE)

    if (ncol(xreg_atipicos_final) != nrow(out_final)) {
      stop("La matriz final de efectos no coincide con las filas de atipicos retenidos.",
           call. = FALSE)
    }
    if (!all(c("type", "ind") %in% names(out_final))) {
      stop("La tabla final de Chen-Liu no contiene tipo e indice para identificar sus columnas.",
           call. = FALSE)
    }
    nombres_evento <- paste0(as.character(out_final$type), as.integer(out_final$ind))
    if (anyNA(nombres_evento) || any(!nzchar(nombres_evento)) ||
        anyDuplicated(nombres_evento)) {
      stop("Los nombres tipo-indice de las intervenciones finales no son validos o son duplicados.",
           call. = FALSE)
    }
    # outliers.effects usa nombres del tipo AO123, IO456, LS789 o TC100.
    # Si discard.outliers pierde los dimnames al reducir la matriz, se
    # reconstruyen desde el propio orden de stage2$outliers. Si los dimnames
    # existen pero no respetan ese orden, se detiene por posible desalineacion.
    if (is.null(colnames(xreg_atipicos_final)) ||
        any(!nzchar(colnames(xreg_atipicos_final)))) {
      colnames(xreg_atipicos_final) <- nombres_evento
    } else if (!identical(as.character(colnames(xreg_atipicos_final)),
                          as.character(nombres_evento))) {
      stop("Los nombres/orden de columnas de efectos no coinciden con la tabla final de intervenciones.",
           call. = FALSE)
    }

    # Repetir el ajuste conjunto hasta que todos los efectos retenidos
    # satisfagan |t| >= cval. Se conserva el orden ARIMA fijo de args.tsmethod.
    iter_refit_conjunto <- 0L
    repeat {
      iter_refit_conjunto <- iter_refit_conjunto + 1L
      if (iter_refit_conjunto > nrow(out_final) + 1L) {
        stop("El refit conjunto no alcanzo estabilidad en el descarte de atipicos.",
             call. = FALSE)
      }

      xreg_final <- if (is.null(xreg)) {
        xreg_atipicos_final
      } else {
        cbind(as.matrix(xreg), xreg_atipicos_final)
      }

      fit_final_conjunto <- tryCatch(
        do.call(stats::arima, c(list(x = y, xreg = xreg_final), args.tsmethod)),
        error = function(e) stop(
          "Fallo la reestimacion final conjunta con calendario + atipicos: ",
          conditionMessage(e), call. = FALSE
        )
      )

      nombres_atipicos <- colnames(xreg_atipicos_final)
      coeficientes <- stats::coef(fit_final_conjunto)
      vcov_coef <- fit_final_conjunto$var.coef

      # En stats::arima los coeficientes siguen este orden:
      # (AR, MA, SAR, SMA, regresores xreg). La matriz var.coef puede
      # contener solo los parametros libres (fit$mask), por lo que no es
      # correcto exigir que sus dimnames reproduzcan los nombres de xreg.
      # Recuperamos primero los indices por posicion y los validamos contra
      # arma, mask y las dimensiones de la matriz de covarianzas.
      arma_final <- fit_final_conjunto$arma
      if (is.null(arma_final) || length(arma_final) < 4L ||
          anyNA(arma_final[1:4])) {
        stop("El ajuste conjunto no contiene un vector arma valido para recuperar los parametros.",
             call. = FALSE)
      }
      n_arma <- sum(as.integer(arma_final[1:4]))
      n_xreg_fijos <- if (is.null(xreg)) 0L else ncol(as.matrix(xreg))
      n_atipicos_final <- ncol(xreg_atipicos_final)
      indices_coef_atipicos <- n_arma + n_xreg_fijos + seq_len(n_atipicos_final)

      if (length(coeficientes) != n_arma + n_xreg_fijos + n_atipicos_final ||
          max(indices_coef_atipicos) > length(coeficientes)) {
        stop(paste0(
          "La estructura de coeficientes del ajuste conjunto no coincide con el diseno: ",
          "ncoef=", length(coeficientes), ", narma=", n_arma,
          ", nxreg_fijo=", n_xreg_fijos,
          ", natipicos=", n_atipicos_final, "."
        ), call. = FALSE)
      }
      if (is.null(dim(vcov_coef)) || nrow(vcov_coef) != ncol(vcov_coef)) {
        stop("La matriz var.coef del ajuste conjunto no es cuadrada o no esta disponible.",
             call. = FALSE)
      }

      # stats::arima guarda var.coef en el orden de los parametros libres.
      # fit$mask indica que posiciones de coeficientes son libres; si por
      # alguna version no existe una mascara compatible, solo se acepta la
      # matriz completa cuando su dimension coincide con length(coeficientes).
      mascara <- fit_final_conjunto$mask
      if (!is.null(mascara) && length(mascara) == length(coeficientes)) {
        indices_libres <- which(as.logical(mascara))
      } else if (nrow(vcov_coef) == length(coeficientes)) {
        indices_libres <- seq_along(coeficientes)
      } else {
        stop(paste0(
          "No se puede mapear var.coef al vector de coeficientes: ncoef=",
          length(coeficientes), ", nrow(var.coef)=", nrow(vcov_coef),
          ", longitud(mask)=", if (is.null(mascara)) 0L else length(mascara), "."
        ), call. = FALSE)
      }
      if (length(indices_libres) != nrow(vcov_coef)) {
        stop("La longitud de fit$mask no coincide con el orden de var.coef.",
             call. = FALSE)
      }
      posiciones_vcov <- match(indices_coef_atipicos, indices_libres)
      if (anyNA(posiciones_vcov) || max(posiciones_vcov) > nrow(vcov_coef)) {
        stop("Uno o mas coeficientes de atipicos no tienen varianza estimable en var.coef.",
             call. = FALSE)
      }

      beta_atipicos <- as.numeric(coeficientes[indices_coef_atipicos])
      names(beta_atipicos) <- nombres_atipicos
      se_atipicos <- sqrt(diag(vcov_coef)[posiciones_vcov])
      names(se_atipicos) <- nombres_atipicos
      t_atipicos <- beta_atipicos / se_atipicos
      names(t_atipicos) <- nombres_atipicos
      if (any(!is.finite(beta_atipicos)) || any(!is.finite(se_atipicos)) ||
          any(se_atipicos <= 0)) {
        stop("El ajuste conjunto produjo coeficientes o errores estandar no finitos para los atipicos.",
             call. = FALSE)
      }
      if (!is.null(logfile)) {
        cat("\nMapeo de coeficientes del ajuste conjunto por posicion validado: ",
            "narma=", n_arma, ", xreg fijo=", n_xreg_fijos,
            ", atipicos=", n_atipicos_final,
            ". Coincidencia de nombres: ",
            all(nombres_atipicos %in% names(coeficientes)), "\n",
            file = logfile, append = TRUE, sep = "")
      }
      if (any(!is.finite(t_atipicos))) {
        stop("El ajuste conjunto produjo estadisticos no finitos para los atipicos.",
             call. = FALSE)
      }

      descartar <- which(abs(t_atipicos) < cval)
      if (!length(descartar)) break

      conservar <- setdiff(seq_len(ncol(xreg_atipicos_final)), descartar)
      if (!length(conservar)) {
        xreg_atipicos_final <- matrix(numeric(0), nrow = n, ncol = 0L)
        out_final <- out_final[FALSE, , drop = FALSE]
        beta_atipicos <- numeric(0)
        t_atipicos <- numeric(0)
        fit_final_conjunto <- tryCatch(
          do.call(stats::arima, c(list(x = y, xreg = xreg), args.tsmethod)),
          error = function(e) stop(
            "Fallo el ajuste con regresores fijos tras descartar todos los atipicos: ",
            conditionMessage(e), call. = FALSE
          )
        )
        break
      }
      xreg_atipicos_final <- xreg_atipicos_final[, conservar, drop = FALSE]
      out_final <- out_final[conservar, , drop = FALSE]
    }

    if (ncol(xreg_atipicos_final)) {
      nombres_atipicos <- colnames(xreg_atipicos_final)
      coeficientes <- stats::coef(fit_final_conjunto)
      vcov_coef <- fit_final_conjunto$var.coef
      arma_final <- fit_final_conjunto$arma
      n_arma <- sum(as.integer(arma_final[1:4]))
      n_xreg_fijos <- if (is.null(xreg)) 0L else ncol(as.matrix(xreg))
      indices_coef_atipicos <- n_arma + n_xreg_fijos + seq_len(ncol(xreg_atipicos_final))
      mascara <- fit_final_conjunto$mask
      if (!is.null(mascara) && length(mascara) == length(coeficientes)) {
        indices_libres <- which(as.logical(mascara))
      } else if (nrow(vcov_coef) == length(coeficientes)) {
        indices_libres <- seq_along(coeficientes)
      } else {
        stop("No se pudo reconstruir la correspondencia entre coeficientes y var.coef en el ajuste final.",
             call. = FALSE)
      }
      if (length(indices_libres) != nrow(vcov_coef)) {
        stop("La longitud de fit$mask no coincide con el orden de var.coef en el ajuste final.",
             call. = FALSE)
      }
      posiciones_vcov <- match(indices_coef_atipicos, indices_libres)
      if (anyNA(posiciones_vcov)) {
        stop("Faltan errores estandar para uno o mas efectos atipicos en el ajuste final.",
             call. = FALSE)
      }
      beta_atipicos <- as.numeric(coeficientes[indices_coef_atipicos])
      names(beta_atipicos) <- nombres_atipicos
      se_atipicos <- sqrt(diag(vcov_coef)[posiciones_vcov])
      names(se_atipicos) <- nombres_atipicos
      t_atipicos <- beta_atipicos / se_atipicos
      out_final$coefhat <- as.numeric(beta_atipicos)
      out_final$tstat <- as.numeric(t_atipicos)
      efectos_finales <- as.numeric(xreg_atipicos_final %*% beta_atipicos)
    } else {
      efectos_finales <- rep(0, n)
    }

    # La llamada guardada se mantiene simbolica y portable. No se imprime
    # el objeto completo, cuya llamada conserva los datos usados en el ajuste.
    if (!is.null(fit_final_conjunto$call) && is.call(fit_final_conjunto$call)) {
      fit_final_conjunto$call[[1L]] <- as.name("arima")
    }

    stage2$xreg <- xreg_atipicos_final
    stage2$xregcoefs <- beta_atipicos
    stage2$xregtstats <- t_atipicos
    stage2$outliers <- out_final
    stage2$fit <- fit_final_conjunto
    stage2$effects <- efectos_finales
    stage2$yadj <- as.numeric(y) - efectos_finales

    if (!is.null(logfile)) {
      cat("\nRefit final corregido: calendario + intervenciones en el mismo modelo.\n",
          file = logfile, append = TRUE)
      capture.output(print(tabla_resumen_ajuste(fit_final_conjunto), row.names = FALSE),
                     file = logfile, append = TRUE)
      cat("sigma2 = ", signif(fit_final_conjunto$sigma2, 8),
          "; logLik = ", signif(as.numeric(stats::logLik(fit_final_conjunto)), 8), "\n",
          file = logfile, append = TRUE, sep = "")
      cat("\nAtipicos finales tras el refit conjunto (coefhat, tstat):\n",
          file = logfile, append = TRUE)
      capture.output(print(out_final), file = logfile, append = TRUE)
    }
  }

  if (is.null(stage2) || is.null(stage2$xreg) || !ncol(as.matrix(stage2$xreg))) {
    out <- data.frame(type = character(), ind = integer(), time = character(),
                      coefhat = numeric(), tstat = numeric())
    return(structure(list(outliers = out, y = as.numeric(y), yadj = as.numeric(y),
                          fit0 = fit0, fit = fit0, effects = NULL, times = NULL,
                          cval = cval, candidatos_localizados = n_candidatos,
                          candidatos_localizados_detalle = candidatos_localizados,
                          candidatos_retenidos_rango = candidatos,
                          candidatos_descartados_rango = descartados_rango),
                     class = "tsoutliers"))
  }

  efectos <- as.numeric(stage2$xreg %*% stage2$xregcoefs)
  y_ajustada <- as.numeric(y) - efectos
  out <- as.data.frame(stage2$outliers, stringsAsFactors = FALSE)
  tiempos <- as.character(stats::time(y)[as.integer(out$ind)])
  out$time <- tiempos
  out <- out[, c("type", "ind", "time", "coefhat", "tstat"), drop = FALSE]
  structure(list(
    outliers = out, y = as.numeric(y), yadj = y_ajustada,
    fit0 = fit0, fit = stage2$fit, effects = efectos,
    # Polinomios AR/MA del ajuste final conjunto; se requieren para proyectar
    # hacia delante los efectos de IO en cada origen de validacion.
    pars = tryCatch(tsoutliers::coefs2poly(stage2$fit), error = function(e) NULL),
    times = stats::time(y)[as.integer(out$ind)], cval = cval,
    candidatos_localizados = n_candidatos,
    candidatos_localizados_detalle = candidatos_localizados,
    candidatos_descartados_rango = descartados_rango,
    candidatos_retenidos_rango = candidatos
  ), class = "tsoutliers")
}

#' Detectar AO, IO, LS y TC con orden ARIMA fijo
#'
#' Se aplica Chen-Liu en dos etapas, conservando el orden SARIMA recibido.
#' Antes del descarte en-masse se verifica el rango conjunto de los regresores
#' fijos y de atípicos, porque check.rank de tsoutliers no incluye los primeros.
#' Si el ajuste fijo falla, se detiene: nunca se llama auto.arima ni se vuelve
#' a explorar una rejilla de modelos.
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
                              logfile = NULL, ejecutar = TRUE) {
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
  if (!is.logical(ejecutar) || length(ejecutar) != 1L || is.na(ejecutar)) {
    stop("'ejecutar' debe ser TRUE o FALSE.", call. = FALSE)
  }
  if (!ejecutar) {
    tabla_vacia <- data.frame(
      fecha = as.Date(character()), tipo = character(), indice = integer(),
      efecto_estimado = numeric(), estadistico = numeric(),
      stringsAsFactors = FALSE
    )
    mensaje <- paste(
      "Deteccion Chen-Liu omitida temporalmente; no se interpreta como ausencia",
      "de atipicos. La serie continua sin ajustes automaticos."
    )
    if (!is.null(logfile)) {
      carpeta_log <- dirname(logfile)
      if (!dir.exists(carpeta_log)) dir.create(carpeta_log, recursive = TRUE,
                                               showWarnings = FALSE)
      writeLines(c(mensaje, paste("Fecha:", Sys.time())), logfile)
    }
    message(mensaje)
    return(list(
      tabla = tabla_vacia, ajuste = NULL, modelo_ajustado = modelo,
      serie = y, serie_ajustada = y, efecto_atipicos = rep(0, length(y)),
      umbral = umbral, maxit = maxit, maxit_iloop = maxit.iloop,
      maxit_oloop = maxit.oloop, tiempo_segundos = 0,
      archivo_log = logfile, delta = delta, version_tsoutliers = NA_character_,
      tipos_evaluados = c("AO", "IO", "LS", "TC"),
      procedimiento = "Chen-Liu pendiente; deteccion omitida por configuracion",
      metodo_descarte = "No ejecutado",
      candidatos_localizados = NA_integer_,
      candidatos_descartados_rango = NA_integer_,
      metodo_estimacion = "No ejecutado; modelo conservado sin ajustes automaticos",
      orden_modelo_atipicos = as.integer(forecast::arimaorder(modelo)),
      estado_deteccion = "pendiente_no_ejecutada",
      motivo = mensaje
    ))
  }
  if (!requireNamespace("tsoutliers", quietly = TRUE)) {
    stop("Instale el paquete 'tsoutliers' para la deteccion iterativa de atipicos.",
         call. = FALSE)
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

  message("Atipicos: Chen-Liu con orden SARIMA fijo y descarte en-masse. ",
          sprintf("(%d,%d,%d)(%d,%d,%d)[%d].", orden[1], orden[2], orden[3],
                  orden_estacional[1], orden_estacional[2], orden_estacional[3], s))
  inicio <- proc.time()[["elapsed"]]
  ajuste_tso <- tryCatch(
    ajustar_tso_rango_completo(
      y = y,
      xreg = xreg_intervencion,
      cval = umbral,
      delta = delta,
      types = c("AO", "IO", "LS", "TC"),
      maxit = maxit,
      maxit.iloop = maxit.iloop,
      maxit.oloop = maxit.oloop,
      args.tsmethod = args_modelo,
      logfile = logfile
    ),
    error = function(e) {
      stop(paste0(
        "El procedimiento Chen-Liu fallo durante una de sus etapas con el ",
        "orden ARIMA fijo. No se ejecutara auto.arima ni una nueva busqueda ",
        "de modelos. Orden regular = (", paste(orden, collapse = ","),
        "); orden estacional = (", paste(orden_estacional, collapse = ","),
        "). Error original: ", conditionMessage(e)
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
    version_tsoutliers = as.character(utils::packageVersion("tsoutliers")),
    tipos_evaluados = c("AO", "IO", "LS", "TC"),
    procedimiento = "Chen-Liu; orden ARIMA fijo; filtro QR sobre [xreg fijo, atípicos] tras diferenciar; descarte en-masse",
    metodo_descarte = "en-masse con control QR de rango completo",
    candidatos_localizados = ajuste_tso$candidatos_localizados,
    candidatos_descartados_rango = ajuste_tso$candidatos_descartados_rango,
    metodo_estimacion = "ARIMA de orden fijo; maxima verosimilitud; sin auto.arima",
    orden_modelo_atipicos = as.integer(forecast::arimaorder(modelo_ajustado)),
    estado_deteccion = "ejecutada",
    motivo = NA_character_
  )
}
