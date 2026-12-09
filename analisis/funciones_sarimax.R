# -----------------------------------------------------------------------------
# funciones_sarimax.R
# Etapas 4 y 5: identificación, estimación y diagnóstico SARIMAX.
# Se mantiene fuera de R/ para no invalidar la caché de las etapas 0-3.
# -----------------------------------------------------------------------------

#' Aplicar las diferencias ARIMA a una matriz de regresores por filas
#'
#' Replica el orden de aplicar_diferencias(): primero diferencia estacional,
#' después diferencia regular. Los regresores que se entregan a Arima siguen
#' en niveles; esta función se usa para revisar su rango tras la diferenciación.
#' @param x Matriz de regresores sin valores faltantes.
#' @param d Diferenciación regular.
#' @param D Diferenciación estacional.
#' @param periodo Periodo estacional.
#' @return Matriz diferenciada.
diferenciar_matriz_xreg <- function(x, d = 0L, D = 0L, periodo = 7L) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  if (is.null(dim(x)) || !nrow(x) || !ncol(x) || any(!is.finite(x))) {
    stop("La matriz de regresores debe ser no vacía y contener solo valores finitos.",
         call. = FALSE)
  }
  if (is.null(colnames(x)) || any(!nzchar(colnames(x))) || anyDuplicated(colnames(x))) {
    stop("La matriz de regresores debe tener nombres de columnas únicos.",
         call. = FALSE)
  }
  if (D > 0L) {
    if (nrow(x) <= periodo * D) {
      stop("No hay suficientes filas para la diferencia estacional de los regresores.",
           call. = FALSE)
    }
    for (i in seq_len(D)) {
      n <- nrow(x)
      x <- x[(periodo + 1L):n, , drop = FALSE] -
        x[seq_len(n - periodo), , drop = FALSE]
    }
  }
  if (d > 0L) {
    for (i in seq_len(d)) {
      n <- nrow(x)
      if (n <= 1L) stop("No hay suficientes filas para diferenciar los regresores.",
                        call. = FALSE)
      x <- x[2:n, , drop = FALSE] - x[seq_len(n - 1L), , drop = FALSE]
    }
  }
  rownames(x) <- NULL
  x
}

#' Seleccionar columnas linealmente independientes tras la diferenciación
#'
#' Se eliminan primero las columnas anuladas y después las dependencias exactas
#' o numéricas mediante un QR incremental. Se conserva el orden original de
#' las columnas para que el resultado sea reproducible.
#' @param x Matriz ya diferenciada.
#' @param tol Tolerancia de rango QR.
#' @return Lista con nombres retenidos/descartados y diagnóstico de rango.
seleccionar_columnas_rango_sarimax <- function(x, tol = 1e-9) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  if (!nrow(x) || !ncol(x) || any(!is.finite(x))) {
    stop("La matriz diferenciada no es válida.", call. = FALSE)
  }
  nombres <- colnames(x)
  if (is.null(nombres)) nombres <- paste0("xreg", seq_len(ncol(x)))
  normas <- sqrt(colSums(x^2))
  activas <- which(is.finite(normas) & normas > tol)
  if (!length(activas)) {
    stop("Todos los regresores quedan anulados después de diferenciar.",
         call. = FALSE)
  }
  x_normalizada <- sweep(x[, activas, drop = FALSE], 2L, normas[activas], "/")
  retenidas_local <- integer(0)
  rango_actual <- 0L
  for (j in seq_along(activas)) {
    columnas <- c(retenidas_local, j)
    prueba <- x_normalizada[, columnas, drop = FALSE]
    rango_nuevo <- qr(prueba, tol = tol)$rank
    if (rango_nuevo > rango_actual) {
      retenidas_local <- c(retenidas_local, j)
      rango_actual <- rango_nuevo
    }
  }
  retenidas <- activas[retenidas_local]
  descartadas <- setdiff(seq_len(ncol(x)), retenidas)
  x_reducida <- x[, retenidas, drop = FALSE]
  x_reducida_normalizada <- sweep(
    x_reducida, 2L, sqrt(colSums(x_reducida^2)), "/"
  )
  condicion <- tryCatch(
    as.numeric(kappa(x_reducida_normalizada, exact = TRUE)),
    error = function(e) NA_real_
  )
  correlacion_maxima <- NA_real_
  if (ncol(x_reducida) > 1L) {
    correlaciones <- suppressWarnings(stats::cor(x_reducida_normalizada))
    correlaciones[lower.tri(correlaciones, diag = TRUE)] <- NA_real_
    correlacion_maxima <- suppressWarnings(max(abs(correlaciones), na.rm = TRUE))
    if (!is.finite(correlacion_maxima)) correlacion_maxima <- NA_real_
  }
  list(
    matriz = x_reducida,
    columnas_retenidas = nombres[retenidas],
    columnas_descartadas = nombres[descartadas],
    columnas_anuladas = nombres[setdiff(seq_len(ncol(x)), activas)],
    rango = as.integer(rango_actual),
    numero_columnas = ncol(x_reducida),
    condicion_estandarizada = condicion,
    correlacion_absoluta_maxima = correlacion_maxima
  )
}

#' Preparar las matrices exógenas para las ramas D=0 y D=1
#'
#' La matriz calendario conserva sus 15 columnas originales. Para D=1, los seis
#' indicadores semanales son anulados por la diferencia de rezago siete y se
#' excluyen del modelo; no se fuerzan columnas sin variación. Se conserva la
#' decisión de constante/deriva obtenida en la etapa 3.
#' @param resultado Objeto de etapas 0-3.
#' @param decisiones_sarimax Configuración de etapas 4-5.
#' @return Lista nombrada D0/D1 con matrices para Arima y sus diagnósticos.
preparar_xreg_sarimax <- function(resultado, decisiones_sarimax) {
  if (!is.list(resultado) || is.null(resultado$xreg_calendario) ||
      is.null(resultado$serie_sin_atipicos)) {
    stop("El objeto de etapas 0-3 no contiene la serie transformada y el calendario.",
         call. = FALSE)
  }
  y <- as.numeric(resultado$serie_sin_atipicos)
  xreg_calendario <- as.matrix(resultado$xreg_calendario)
  storage.mode(xreg_calendario) <- "double"
  if (nrow(xreg_calendario) != length(y) || any(!is.finite(xreg_calendario)) ||
      any(!is.finite(y))) {
    stop("La serie y la matriz de calendario no están completas y alineadas.",
         call. = FALSE)
  }
  nombres_esperados <- c(
    paste0("dia_", c("lunes", "martes", "miercoles", "jueves", "viernes", "sabado")),
    "festivo_fijo", "festivo_ley_emiliani", "dias_previos_semana_santa",
    "jueves_santo", "viernes_santo", "puente_viernes_previo",
    "retorno_martes_posterior_festivo", "vispera_navidad", "vispera_ano_nuevo"
  )
  if (ncol(xreg_calendario) != 15L || is.null(colnames(xreg_calendario)) ||
      anyDuplicated(colnames(xreg_calendario)) ||
      !setequal(colnames(xreg_calendario), nombres_esperados)) {
    stop("La matriz debe contener exactamente los 15 regresores esperados del calendario colombiano.",
         call. = FALSE)
  }
  # Fijar el orden canónico evita diferencias silenciosas entre versiones del CSV.
  xreg_calendario <- xreg_calendario[, nombres_esperados, drop = FALSE]
  periodo <- as.integer(resultado$frecuencia)
  d <- as.integer(decisiones_sarimax$d)
  ramas <- stats::setNames(vector("list", 2L), c("D0", "D1"))
  resumen <- list()
  detalle_columnas <- list()

  for (D in as.integer(decisiones_sarimax$D)) {
    rama <- paste0("D", D)
    xreg_diferenciada <- diferenciar_matriz_xreg(
      xreg_calendario, d = d, D = D, periodo = periodo
    )
    seleccion <- seleccionar_columnas_rango_sarimax(
      xreg_diferenciada, tol = decisiones_sarimax$tolerancia_rango
    )
    xreg_reducido <- xreg_calendario[, seleccion$columnas_retenidas, drop = FALSE]

    decision_constante <- resultado$decision_constante_por_D[[rama]]
    if (is.null(decision_constante) || is.null(decision_constante$incluir)) {
      stop("No se encontró la decisión de constante/deriva de la rama ", rama,
           " en el objeto de etapas 0-3.", call. = FALSE)
    }
    xreg_deterministico <- crear_xreg_constante(
      n = length(y), d = d, D = D,
      incluir = isTRUE(decision_constante$incluir)
    )
    xreg_modelo <- combinar_xreg(xreg_reducido, xreg_deterministico)
    if (is.null(xreg_modelo)) {
      stop("La matriz SARIMAX de la rama ", rama, " quedó vacía.", call. = FALSE)
    }
    xreg_modelo_diferenciada <- diferenciar_matriz_xreg(
      xreg_modelo, d = d, D = D, periodo = periodo
    )
    control_rango <- seleccionar_columnas_rango_sarimax(
      xreg_modelo_diferenciada, tol = decisiones_sarimax$tolerancia_rango
    )
    if (length(control_rango$columnas_descartadas)) {
      stop("La matriz SARIMAX de ", rama,
           " presenta dependencia después de incorporar constante/deriva: ",
           paste(control_rango$columnas_descartadas, collapse = ", "),
           ". Revise la codificación antes de estimar.", call. = FALSE)
    }
    if (control_rango$rango != ncol(xreg_modelo)) {
      stop("La matriz SARIMAX de ", rama, " no tiene rango completo.", call. = FALSE)
    }

    columnas_calendario <- colnames(xreg_modelo)
    nombre_det <- if (is.null(xreg_deterministico)) character(0) else
      colnames(xreg_deterministico)
    for (nm in colnames(xreg_calendario)) {
      detalle_columnas[[length(detalle_columnas) + 1L]] <- data.frame(
        rama = rama,
        variable = nm,
        tipo = if (grepl("^dia_", nm)) "Día de semana" else "Festivo/evento",
        retenido = nm %in% columnas_calendario,
        descartado_diferenciacion = nm %in% seleccion$columnas_anuladas,
        descartado_por_dependencia = nm %in% setdiff(
          seleccion$columnas_descartadas, seleccion$columnas_anuladas
        ),
        stringsAsFactors = FALSE
      )
    }
    if (length(nombre_det)) {
      detalle_columnas[[length(detalle_columnas) + 1L]] <- data.frame(
        rama = rama, variable = nombre_det, tipo = "Componente determinístico",
        retenido = TRUE, descartado_diferenciacion = FALSE,
        descartado_por_dependencia = FALSE, stringsAsFactors = FALSE
      )
    }

    resumen[[rama]] <- data.frame(
      rama = rama, d = d, D = D, periodo = periodo,
      n_observaciones_original = length(y),
      n_observaciones_diferenciadas = nrow(xreg_modelo_diferenciada),
      n_regresores_calendario_originales = ncol(xreg_calendario),
      n_regresores_calendario_retenidos = ncol(xreg_reducido),
      n_regresores_anulados_o_dependientes = length(seleccion$columnas_descartadas),
      columnas_descartadas = if (length(seleccion$columnas_descartadas)) {
        paste(seleccion$columnas_descartadas, collapse = "; ")
      } else "Ninguna",
      componente_deterministico = if (length(nombre_det)) nombre_det else "No incluido",
      rango = control_rango$rango,
      numero_columnas_modelo = ncol(xreg_modelo),
      condicion_estandarizada = control_rango$condicion_estandarizada,
      correlacion_absoluta_maxima = control_rango$correlacion_absoluta_maxima,
      criterio_constante = decision_constante$metodo,
      estadistico_constante = decision_constante$estadistico,
      stringsAsFactors = FALSE
    )
    ramas[[rama]] <- list(
      xreg = xreg_modelo,
      xreg_calendario = xreg_reducido,
      xreg_diferenciada = xreg_modelo_diferenciada,
      seleccion_rango = seleccion,
      control_rango_final = control_rango,
      decision_constante = decision_constante
    )
  }
  list(
    ramas = ramas,
    resumen = do.call(rbind, resumen),
    detalle_columnas = do.call(rbind, detalle_columnas),
    nombres_originales = colnames(xreg_calendario)
  )
}

#' Identificar las órdenes ARMA después de retirar la parte exógena
#'
#' Para cada D se diferencia la serie y sus regresores con la misma operación,
#' se estima una regresión preliminar por mínimos cuadrados y se aplica EACF y
#' las restricciones estacionales ACF/PACF sobre sus residuos.
#' @param resultado Objeto de etapas 0-3.
#' @param matrices_xreg Resultado de preparar_xreg_sarimax().
#' @param decisiones_sarimax Configuración de etapas 4-5.
#' @return Lista por rama con regresión preliminar, EACF y candidatos.
identificar_ramas_sarimax <- function(resultado, matrices_xreg,
                                      decisiones_sarimax) {
  y <- resultado$serie_sin_atipicos
  periodo <- as.integer(resultado$frecuencia)
  d <- as.integer(decisiones_sarimax$d)
  salida <- stats::setNames(vector("list", length(decisiones_sarimax$D)),
                            paste0("D", decisiones_sarimax$D))

  for (D in as.integer(decisiones_sarimax$D)) {
    rama <- paste0("D", D)
    xreg <- matrices_xreg$ramas[[rama]]$xreg
    y_diferenciada <- aplicar_diferencias(y, d = d, D = D, periodo = periodo)
    xreg_diferenciada <- diferenciar_matriz_xreg(
      xreg, d = d, D = D, periodo = periodo
    )
    if (nrow(xreg_diferenciada) != length(y_diferenciada)) {
      stop("La diferencia de la serie y la matriz exógena no quedó alineada en ",
           rama, ".", call. = FALSE)
    }
    qr_x <- qr(xreg_diferenciada,
               tol = decisiones_sarimax$tolerancia_rango)
    if (qr_x$rank != ncol(xreg_diferenciada)) {
      stop("La matriz exógena diferenciada perdió rango en ", rama,
           " antes de la identificación EACF.", call. = FALSE)
    }
    ajuste_preliminar <- stats::lm.fit(
      x = xreg_diferenciada, y = as.numeric(y_diferenciada),
      tol = decisiones_sarimax$tolerancia_rango
    )
    residuos <- as.numeric(ajuste_preliminar$residuals)
    if (any(!is.finite(ajuste_preliminar$coefficients))) {
      stop("La regresión preliminar exógena no pudo estimar todos los coeficientes en ",
           rama, ". Revise rango y condición de los regresores.", call. = FALSE)
    }
    if (any(!is.finite(residuos))) {
      stop("La regresión preliminar exógena produjo residuos no finitos en ",
           rama, ".", call. = FALSE)
    }
    residuos_ts <- stats::ts(residuos, frequency = periodo)
    identificacion <- identificar_serie(
      residuos_ts,
      lag_max = min(decisiones_sarimax$lag_max_eacf, length(residuos) - 1L),
      ar_max = decisiones_sarimax$ar_max_eacf,
      ma_max = decisiones_sarimax$ma_max_eacf
    )

    override <- NULL
    if (!is.null(decisiones_sarimax$pares_eacf_por_D) &&
        rama %in% names(decisiones_sarimax$pares_eacf_por_D)) {
      override <- decisiones_sarimax$pares_eacf_por_D[[rama]]
    }
    if (is.null(override) && !is.null(resultado$decisiones$pares_eacf_por_D) &&
        rama %in% names(resultado$decisiones$pares_eacf_por_D)) {
      override <- resultado$decisiones$pares_eacf_por_D[[rama]]
    }
    if (is.null(override) && !is.null(resultado$decisiones$pares_eacf)) {
      override <- resultado$decisiones$pares_eacf
    }
    usar_respaldo <- if (!is.null(decisiones_sarimax$usar_respaldo_eacf)) {
      isTRUE(decisiones_sarimax$usar_respaldo_eacf)
    } else isTRUE(resultado$decisiones$usar_respaldo_eacf)

    candidatos <- construir_candidatos_eacf(
      identificacion, residuos_ts,
      periodo = periodo,
      pares_eacf_override = override,
      max_orden_estacional = decisiones_sarimax$max_orden_estacional,
      ventana_filas = decisiones_sarimax$ventana_filas_eacf,
      ventana_columnas = decisiones_sarimax$ventana_columnas_eacf,
      max_x = decisiones_sarimax$max_x_eacf,
      numero_pares = decisiones_sarimax$numero_pares_eacf,
      serie_acf_pacf = residuos_ts,
      usar_criterio_respaldo = usar_respaldo
    )

    simbolos <- as.data.frame(identificacion$eacf_simbolos,
                              stringsAsFactors = FALSE,
                              check.names = FALSE)
    simbolos <- cbind(p = seq_len(nrow(simbolos)) - 1L, simbolos)
    valores <- as.data.frame(identificacion$eacf,
                             stringsAsFactors = FALSE,
                             check.names = FALSE)
    valores <- cbind(p = seq_len(nrow(valores)) - 1L, valores)
    coeficientes <- data.frame(
      variable = colnames(xreg_diferenciada),
      estimacion_OLS = as.numeric(ajuste_preliminar$coefficients),
      stringsAsFactors = FALSE
    )
    serie_residuos <- data.frame(
      indice = seq_along(residuos),
      residuo = residuos,
      stringsAsFactors = FALSE
    )
    salida[[rama]] <- list(
      serie_diferenciada = y_diferenciada,
      xreg_diferenciada = xreg_diferenciada,
      ajuste_preliminar = ajuste_preliminar,
      coeficientes_preliminares = coeficientes,
      residuos = residuos_ts,
      serie_residuos = serie_residuos,
      identificacion = identificacion,
      eacf_simbolos = simbolos,
      eacf_valores = valores,
      candidatos = candidatos
    )
  }
  salida
}

#' Diagnosticar un ajuste SARIMAX y separar coeficientes dinámicos y exógenos
#'
#' La significancia de parámetros ARMA y la de regresores se reportan por
#' separado. No se exige que todas las variables de calendario sean
#' individualmente significativas para que el modelo pueda ser examinado.
#' @param modelo Ajuste forecast::Arima.
#' @param xreg_nombres Nombres de columnas usados en el modelo.
#' @param periodo Periodo estacional.
#' @param alpha Nivel de significancia.
#' @return Lista de diagnósticos.
diagnosticar_modelo_sarimax <- function(modelo, xreg_nombres,
                                        periodo = 7L, alpha = 0.05) {
  raices <- raices_modelo(modelo)
  residuos <- residuos_diagnostico(modelo)
  parametros <- tabla_parametros_modelo(modelo)
  xreg_nombres <- as.character(xreg_nombres)
  deterministicas <- intersect(xreg_nombres, c("constante", "deriva"))
  exogenas <- setdiff(xreg_nombres, deterministicas)
  parametros$tipo <- ifelse(
    parametros$parametro %in% exogenas, "Regresor exógeno",
    ifelse(parametros$parametro %in% deterministicas, "Componente determinístico",
           ifelse(parametros$componente_dinamico, "Parámetro ARMA", "Otro"))
  )
  parametros$significativo_5 <- is.finite(parametros$valor_p_aprox) &
    parametros$valor_p_aprox < alpha
  parametros_dinamicos <- parametros[parametros$tipo == "Parámetro ARMA", , drop = FALSE]
  parametros_exogenos <- parametros[parametros$tipo == "Regresor exógeno", , drop = FALSE]
  dinamicos_ok <- if (!nrow(parametros_dinamicos)) TRUE else
    all(parametros_dinamicos$significativo_5)
  qlb <- ljung_box(modelo, rezagos = as.integer(periodo) * 1:3)
  ljung_ok <- nrow(qlb) > 0L && all(qlb$valor_p >= alpha)
  acf_pacf <- if (length(residuos) > 2L) {
    resumen_acf_pacf(residuos,
                     seq_len(min(3L * as.integer(periodo), length(residuos) - 1L)))
  } else data.frame()
  normalidad <- diagnostico_normalidad(residuos)
  acf_picos <- if (nrow(acf_pacf)) sum(acf_pacf$ACF_significativa, na.rm = TRUE) else NA_integer_
  pacf_picos <- if (nrow(acf_pacf)) sum(acf_pacf$PACF_significativa, na.rm = TRUE) else NA_integer_
  raices_ok <- isTRUE(raices$estacionario) && isTRUE(raices$invertible)
  exog_significativos <- if (nrow(parametros_exogenos)) {
    sum(parametros_exogenos$significativo_5, na.rm = TRUE)
  } else 0L
  normalidad_ok <- isTRUE(normalidad$valor_p[1] >= alpha)
  resumen <- data.frame(
    raices_ok = raices_ok,
    estacionario = isTRUE(raices$estacionario),
    invertible = isTRUE(raices$invertible),
    n_parametros_dinamicos = nrow(parametros_dinamicos),
    n_parametros_dinamicos_significativos = sum(parametros_dinamicos$significativo_5,
                                                 na.rm = TRUE),
    significancia_dinamicos_ok = dinamicos_ok,
    n_regresores_exogenos = nrow(parametros_exogenos),
    n_regresores_exogenos_significativos = exog_significativos,
    porcentaje_exogenos_significativos = if (nrow(parametros_exogenos)) {
      exog_significativos / nrow(parametros_exogenos)
    } else NA_real_,
    ljung_box_ok = ljung_ok,
    ljung_box_p_minimo = if (nrow(qlb)) min(qlb$valor_p) else NA_real_,
    n_picos_acf = acf_picos,
    n_picos_pacf = pacf_picos,
    jarque_bera = normalidad$JB[1],
    jarque_bera_p = normalidad$valor_p[1],
    normalidad_ok = normalidad_ok,
    diagnostico_residual_basico_ok = raices_ok && ljung_ok,
    stringsAsFactors = FALSE
  )
  list(
    raices = raices,
    parametros = parametros,
    parametros_dinamicos = parametros_dinamicos,
    parametros_exogenos = parametros_exogenos,
    acf_residuos = acf_pacf,
    ljung_box = qlb,
    normalidad = normalidad,
    resumen = resumen,
    residuos = residuos,
    alpha = alpha
  )
}

#' Crear la etiqueta canónica de una especificación SARIMAX
etiqueta_sarimax <- function(fila, periodo = 7L) {
  sprintf("SARIMAX(%d,%d,%d)(%d,%d,%d)[%d]",
          as.integer(fila$p), as.integer(fila$d), as.integer(fila$q),
          as.integer(fila$P), as.integer(fila$D), as.integer(fila$Q),
          as.integer(periodo))
}

#' Ejecutar CSS, ML y diagnósticos de una rama SARIMAX
#'
#' CSS se compara en muestra común, conforme al procedimiento existente. Todos
#' los candidatos CSS válidos se reestiman por ML para poder diagnosticar sus
#' raíces, parámetros, ACF/PACF, Ljung-Box y normalidad.
#' @param serie Serie transformada.
#' @param xreg Matriz exógena de la rama.
#' @param candidatos Tabla p,q,P,Q.
#' @param D Diferencia estacional de la rama.
#' @param periodo Periodo estacional.
#' @param decisiones_sarimax Configuración.
#' @return Comparación, ajustes ML y diagnósticos de la rama.
estimar_rama_sarimax <- function(serie, xreg, candidatos, D, periodo,
                                 decisiones_sarimax) {
  comparacion <- comparar_modelos(
    serie = serie, d = decisiones_sarimax$d, D = D,
    periodo = periodo, xreg = xreg,
    candidatos = candidatos,
    mostrar_progreso = isTRUE(decisiones_sarimax$mostrar_progreso),
    cada = decisiones_sarimax$cada_progreso,
    criterios_ml = c("BIC", "AIC")
  )
  tabla_css <- comparacion$tabla
  tabla_css$modelo <- sub("^SARIMA", "SARIMAX", tabla_css$modelo)
  tabla_css$orden_BIC_CSS <- rank(tabla_css$BIC, ties.method = "min", na.last = "keep")
  tabla_css$orden_AIC_CSS <- rank(tabla_css$AIC, ties.method = "min", na.last = "keep")

  ajustes_ml <- stats::setNames(vector("list", nrow(tabla_css)), tabla_css$modelo)
  diagnosticos <- stats::setNames(vector("list", nrow(tabla_css)), tabla_css$modelo)
  filas_resumen <- vector("list", nrow(tabla_css))
  filas_parametros <- list()
  filas_ljung <- list()
  filas_acf <- list()
  filas_normalidad <- list()
  filas_raices <- list()
  combinar_filas <- function(xs) {
    xs <- Filter(function(z) is.data.frame(z) && nrow(z) > 0L, xs)
    if (!length(xs)) return(data.frame())
    columnas <- unique(unlist(lapply(xs, names), use.names = FALSE))
    xs <- lapply(xs, function(z) {
      faltan <- setdiff(columnas, names(z))
      for (nm in faltan) z[[nm]] <- NA
      z[, columnas, drop = FALSE]
    })
    do.call(rbind, xs)
  }

  for (i in seq_len(nrow(tabla_css))) {
    fila <- tabla_css[i, , drop = FALSE]
    nombre <- fila$modelo
    nombre_sarima <- sub("^SARIMAX", "SARIMA", nombre)
    if (isTRUE(decisiones_sarimax$mostrar_progreso) &&
        (i == 1L || i %% as.integer(decisiones_sarimax$cada_progreso) == 0L ||
         i == nrow(tabla_css))) {
      message("SARIMAX D=", D, ": ajuste ML y diagnosticos del candidato ",
              i, " de ", nrow(tabla_css), ".")
    }
    if (!isTRUE(fila$ajuste_css_ok)) {
      ajustes_ml[[nombre]] <- NULL
      diagnosticos[[nombre]] <- NULL
      filas_resumen[[i]] <- data.frame(
        modelo = nombre, D = D, ajuste_ml_ok = FALSE,
        error_ml = "No se calculó ML porque el ajuste CSS no fue válido.",
        stringsAsFactors = FALSE
      )
      next
    }

    ajuste <- comparacion$ajustes_ml[[nombre_sarima]]
    if (is.null(ajuste) || inherits(ajuste, "error")) {
      ajuste <- tryCatch(
        ajustar_modelo(
          serie, p = fila$p, d = fila$d, q = fila$q,
          P = fila$P, D = fila$D, Q = fila$Q,
          periodo = periodo, xreg = xreg, metodo = "ML"
        ),
        error = function(e) e
      )
    }
    if (inherits(ajuste, "error")) {
      ajustes_ml[[nombre]] <- NULL
      diagnosticos[[nombre]] <- NULL
      filas_resumen[[i]] <- data.frame(
        modelo = nombre, D = D, ajuste_ml_ok = FALSE,
        error_ml = conditionMessage(ajuste),
        stringsAsFactors = FALSE
      )
      next
    }
    ajustes_ml[[nombre]] <- ajuste
    dg <- tryCatch(
      diagnosticar_modelo_sarimax(
        ajuste, xreg_nombres = colnames(xreg),
        periodo = periodo, alpha = decisiones_sarimax$alpha
      ),
      error = function(e) e
    )
    if (inherits(dg, "error")) {
      diagnosticos[[nombre]] <- NULL
      filas_resumen[[i]] <- data.frame(
        modelo = nombre, D = D, ajuste_ml_ok = TRUE,
        error_ml = "", error_diagnostico = conditionMessage(dg),
        AIC_ML = suppressWarnings(tryCatch(as.numeric(stats::AIC(ajuste)),
                                           error = function(e) NA_real_)),
        BIC_ML = suppressWarnings(tryCatch(as.numeric(stats::BIC(ajuste)),
                                           error = function(e) NA_real_)),
        stringsAsFactors = FALSE
      )
      next
    }
    diagnosticos[[nombre]] <- dg
    fila_dg <- dg$resumen
    fila_dg$modelo <- nombre
    fila_dg$D <- D
    fila_dg$ajuste_ml_ok <- TRUE
    fila_dg$error_ml <- ""
    fila_dg$error_diagnostico <- ""
    fila_dg$AIC_ML <- suppressWarnings(tryCatch(
      as.numeric(stats::AIC(ajuste)), error = function(e) NA_real_
    ))
    fila_dg$BIC_ML <- suppressWarnings(tryCatch(
      as.numeric(stats::BIC(ajuste)), error = function(e) NA_real_
    ))
    filas_resumen[[i]] <- fila_dg

    parametros <- dg$parametros
    if (nrow(parametros)) {
      parametros$modelo <- nombre
      parametros$rama <- paste0("D", D)
      filas_parametros[[length(filas_parametros) + 1L]] <- parametros
    }
    if (nrow(dg$ljung_box)) {
      lb <- dg$ljung_box
      lb$modelo <- nombre
      filas_ljung[[length(filas_ljung) + 1L]] <- lb
    }
    if (nrow(dg$acf_residuos)) {
      ac <- dg$acf_residuos
      ac$modelo <- nombre
      filas_acf[[length(filas_acf) + 1L]] <- ac
    }
    norm <- dg$normalidad
    norm$modelo <- nombre
    filas_normalidad[[length(filas_normalidad) + 1L]] <- norm
    raiz <- dg$raices
    componentes <- list()
    if (length(raiz$raices_AR)) {
      componentes[[length(componentes) + 1L]] <- data.frame(
        modelo = nombre, componente = "AR",
        raiz = sprintf("%.8f %+.8fi", Re(raiz$raices_AR), Im(raiz$raices_AR)),
        modulo = raiz$modulos_AR, stringsAsFactors = FALSE
      )
    }
    if (length(raiz$raices_MA)) {
      componentes[[length(componentes) + 1L]] <- data.frame(
        modelo = nombre, componente = "MA",
        raiz = sprintf("%.8f %+.8fi", Re(raiz$raices_MA), Im(raiz$raices_MA)),
        modulo = raiz$modulos_MA, stringsAsFactors = FALSE
      )
    }
    if (length(componentes)) {
      filas_raices[[length(filas_raices) + 1L]] <- do.call(rbind, componentes)
    }
  }

  resumen_ml <- combinar_filas(filas_resumen)
  if (!nrow(resumen_ml)) {
    resumen_ml <- data.frame(modelo = character(), D = integer(),
                             stringsAsFactors = FALSE)
  }
  tabla <- merge(tabla_css, resumen_ml, by = c("modelo", "D"),
                 all.x = TRUE, sort = FALSE, suffixes = c("_CSS", ""))
  columnas_diagnostico <- c(
    "raices_ok", "estacionario", "invertible", "n_parametros_dinamicos",
    "n_parametros_dinamicos_significativos", "significancia_dinamicos_ok",
    "n_regresores_exogenos", "n_regresores_exogenos_significativos",
    "porcentaje_exogenos_significativos", "ljung_box_ok",
    "ljung_box_p_minimo", "n_picos_acf", "n_picos_pacf", "jarque_bera",
    "jarque_bera_p", "normalidad_ok", "diagnostico_residual_basico_ok",
    "ajuste_ml_ok", "error_ml", "error_diagnostico", "AIC_ML", "BIC_ML"
  )
  for (nm in setdiff(columnas_diagnostico, names(tabla))) tabla[[nm]] <- NA
  tabla <- tabla[order(is.na(tabla$BIC), tabla$BIC), , drop = FALSE]
  rownames(tabla) <- NULL

  validos <- which(tabla$ajuste_css_ok & is.finite(tabla$BIC) & is.finite(tabla$AIC))
  finalistas <- list()
  if (length(validos)) {
    i_bic <- validos[which.min(tabla$BIC[validos])]
    i_aic <- validos[which.min(tabla$AIC[validos])]
    indices <- unique(c(i_bic, i_aic))
    finalistas <- tabla[indices, , drop = FALSE]
    finalistas$criterio_CSS <- vapply(indices, function(j) {
      etiquetas <- character(0)
      if (j == i_bic) etiquetas <- c(etiquetas, "BIC mínimo")
      if (j == i_aic) etiquetas <- c(etiquetas, "AIC mínimo")
      paste(etiquetas, collapse = " y ")
    }, character(1))
  } else {
    finalistas <- data.frame()
  }

  combinar_tablas <- function(xs) {
    xs <- Filter(function(z) is.data.frame(z) && nrow(z) > 0L, xs)
    if (!length(xs)) return(data.frame())
    columnas <- unique(unlist(lapply(xs, names), use.names = FALSE))
    xs <- lapply(xs, function(z) {
      faltan <- setdiff(columnas, names(z))
      for (nm in faltan) z[[nm]] <- NA
      z[, columnas, drop = FALSE]
    })
    do.call(rbind, xs)
  }
  list(
    comparacion_css = comparacion,
    tabla = tabla,
    finalistas = finalistas,
    ajustes_ml = ajustes_ml,
    diagnosticos = diagnosticos,
    parametros = combinar_tablas(filas_parametros),
    ljung_box = combinar_tablas(filas_ljung),
    acf_residuos = combinar_tablas(filas_acf),
    normalidad = combinar_tablas(filas_normalidad),
    raices = combinar_tablas(filas_raices),
    xreg_nombres = colnames(xreg),
    protocolo = list(
      d = decisiones_sarimax$d, D = D, periodo = periodo,
      n_candidatos = nrow(candidatos),
      metodo_comparacion = "CSS sobre muestra común dentro de la rama D",
      metodo_estimacion_diagnostico = "Máxima verosimilitud para todos los candidatos CSS válidos",
      criterio_rank = "AIC y BIC no se comparan con la otra rama D"
    )
  )
}

#' Ejecutar las etapas 4 y 5 para ambas ramas estacionales
#' @param resultado Objeto de etapas 0-3.
#' @param decisiones_sarimax Lista de configuración.
#' @return Objeto SARIMAX completo.
ejecutar_etapas_4_5_sarimax <- function(resultado, decisiones_sarimax) {
  if (!is.list(decisiones_sarimax)) {
    stop("La configuración SARIMAX debe ser una lista.", call. = FALSE)
  }
  campos_requeridos <- c(
    "lambda_esperado", "d", "D", "periodo", "lag_max_eacf", "ar_max_eacf",
    "ma_max_eacf", "ventana_filas_eacf", "ventana_columnas_eacf",
    "max_x_eacf", "numero_pares_eacf", "max_orden_estacional",
    "usar_respaldo_eacf", "tolerancia_rango", "alpha", "mostrar_progreso",
    "cada_progreso"
  )
  faltantes <- setdiff(campos_requeridos, names(decisiones_sarimax))
  if (length(faltantes)) {
    stop("Faltan decisiones SARIMAX: ", paste(faltantes, collapse = ", "),
         call. = FALSE)
  }
  entero_valido <- function(x) {
    length(x) == 1L && !is.na(x) && is.finite(x) &&
      x >= 0 && x == as.integer(x)
  }
  if (!entero_valido(decisiones_sarimax$d) || decisiones_sarimax$d != 0L) {
    stop("La configuración actual del proyecto requiere d = 0.", call. = FALSE)
  }
  if (length(decisiones_sarimax$D) != 2L || anyNA(decisiones_sarimax$D) ||
      !setequal(as.integer(decisiones_sarimax$D), c(0L, 1L)) ||
      anyDuplicated(as.integer(decisiones_sarimax$D))) {
    stop("Las ramas estacionales deben ser exactamente D = 0 y D = 1.",
         call. = FALSE)
  }
  if (!entero_valido(decisiones_sarimax$periodo) || decisiones_sarimax$periodo != 7L) {
    stop("La configuración actual requiere periodo estacional s = 7.",
         call. = FALSE)
  }
  if (length(decisiones_sarimax$lambda_esperado) != 1L ||
      !is.finite(decisiones_sarimax$lambda_esperado) ||
      abs(as.numeric(decisiones_sarimax$lambda_esperado) - 0.68) > 1e-8) {
    stop("La configuración actual requiere lambda Box-Cox = 0.68.",
         call. = FALSE)
  }
  if (length(decisiones_sarimax$alpha) != 1L ||
      !is.finite(decisiones_sarimax$alpha) ||
      decisiones_sarimax$alpha <= 0 || decisiones_sarimax$alpha >= 1) {
    stop("'alpha' debe estar estrictamente entre 0 y 1.", call. = FALSE)
  }
  if (length(decisiones_sarimax$tolerancia_rango) != 1L ||
      !is.finite(decisiones_sarimax$tolerancia_rango) ||
      decisiones_sarimax$tolerancia_rango <= 0) {
    stop("'tolerancia_rango' debe ser positiva y finita.", call. = FALSE)
  }
  enteros_config <- c(
    decisiones_sarimax$lag_max_eacf, decisiones_sarimax$ar_max_eacf,
    decisiones_sarimax$ma_max_eacf, decisiones_sarimax$ventana_filas_eacf,
    decisiones_sarimax$ventana_columnas_eacf, decisiones_sarimax$max_x_eacf,
    decisiones_sarimax$numero_pares_eacf,
    decisiones_sarimax$max_orden_estacional, decisiones_sarimax$cada_progreso
  )
  if (any(!is.finite(enteros_config)) || any(enteros_config < 1) ||
      any(enteros_config != as.integer(enteros_config))) {
    stop("Los límites de identificación y progreso deben ser enteros positivos.",
         call. = FALSE)
  }
  if (!is.logical(decisiones_sarimax$usar_respaldo_eacf) ||
      length(decisiones_sarimax$usar_respaldo_eacf) != 1L ||
      is.na(decisiones_sarimax$usar_respaldo_eacf) ||
      !is.logical(decisiones_sarimax$mostrar_progreso) ||
      length(decisiones_sarimax$mostrar_progreso) != 1L ||
      is.na(decisiones_sarimax$mostrar_progreso)) {
    stop("Las opciones de respaldo EACF y progreso deben ser lógicas.",
         call. = FALSE)
  }
  if (decisiones_sarimax$ventana_filas_eacf > decisiones_sarimax$ventana_columnas_eacf ||
      decisiones_sarimax$ar_max_eacf + 1L < decisiones_sarimax$ventana_filas_eacf ||
      decisiones_sarimax$ma_max_eacf + 1L < decisiones_sarimax$ventana_columnas_eacf) {
    stop("Los máximos EACF no permiten construir la ventana configurada.",
         call. = FALSE)
  }
  if (!identical(resultado$estado, "seleccion_pendiente")) {
    stop("El objeto base no está en el estado esperado de etapas 0-3.",
         call. = FALSE)
  }
  if (!isTRUE(all.equal(as.numeric(resultado$boxcox$lambda_usado),
                        as.numeric(decisiones_sarimax$lambda_esperado),
                        tolerance = 1e-8))) {
    stop("El lambda Box-Cox del objeto base no coincide con el valor fijado para SARIMAX.",
         call. = FALSE)
  }
  if (!identical(as.integer(resultado$d), as.integer(decisiones_sarimax$d))) {
    stop("La diferenciación regular de etapas 0-3 no coincide con la configuración SARIMAX.",
         call. = FALSE)
  }
  if (!identical(as.integer(resultado$frecuencia),
                 as.integer(decisiones_sarimax$periodo))) {
    stop("El periodo estacional de etapas 0-3 no coincide con la configuración SARIMAX.",
         call. = FALSE)
  }
  matrices <- preparar_xreg_sarimax(resultado, decisiones_sarimax)
  identificaciones <- identificar_ramas_sarimax(resultado, matrices,
                                                 decisiones_sarimax)
  comparaciones <- stats::setNames(vector("list", length(decisiones_sarimax$D)),
                                    paste0("D", decisiones_sarimax$D))
  for (D in as.integer(decisiones_sarimax$D)) {
    rama <- paste0("D", D)
    candidatos <- identificaciones[[rama]]$candidatos$candidatos
    comparaciones[[rama]] <- tryCatch(
      estimar_rama_sarimax(
        serie = resultado$serie_sin_atipicos,
        xreg = matrices$ramas[[rama]]$xreg,
        candidatos = candidatos,
        D = D,
        periodo = resultado$frecuencia,
        decisiones_sarimax = decisiones_sarimax
      ),
      error = function(e) list(
        error = conditionMessage(e),
        tabla = data.frame(), finalistas = data.frame(),
        parametros = data.frame(), ljung_box = data.frame(),
        acf_residuos = data.frame(), normalidad = data.frame(),
        raices = data.frame(), ajustes_ml = list(), diagnosticos = list(),
        xreg_nombres = colnames(matrices$ramas[[rama]]$xreg)
      )
    )
  }

  tablas_modelos <- lapply(comparaciones, function(z) z$tabla)
  tablas_modelos <- Filter(function(z) is.data.frame(z) && nrow(z) > 0L,
                           tablas_modelos)
  resumen_modelos <- if (length(tablas_modelos)) {
    do.call(rbind, tablas_modelos)
  } else data.frame()
  if (nrow(resumen_modelos)) {
    resumen_modelos <- resumen_modelos[order(resumen_modelos$D,
                                             resumen_modelos$BIC), , drop = FALSE]
    rownames(resumen_modelos) <- NULL
  }

  tablas_finalistas <- lapply(names(comparaciones), function(rama) {
    z <- comparaciones[[rama]]$finalistas
    if (!is.data.frame(z) || !nrow(z)) return(NULL)
    z$rama <- rama
    z
  })
  tablas_finalistas <- Filter(Negate(is.null), tablas_finalistas)
  finalistas <- if (length(tablas_finalistas)) do.call(rbind, tablas_finalistas) else
    data.frame()

  resumen_ramas <- do.call(rbind, lapply(names(comparaciones), function(rama) {
    cmp <- comparaciones[[rama]]
    z <- cmp$tabla
    if (!is.data.frame(z) || !nrow(z)) {
      return(data.frame(
        rama = rama, n_candidatos = nrow(identificaciones[[rama]]$candidatos$candidatos),
        n_css_validos = 0L, n_ml_validos = 0L,
        n_raices_admisibles = 0L, n_ljung_box_ok = 0L,
        n_diagnostico_residual_basico_ok = 0L,
        mejor_BIC_CSS = NA_character_, mejor_AIC_CSS = NA_character_,
        error = if (is.null(cmp$error)) "No se obtuvieron resultados de estimacion." else cmp$error,
        stringsAsFactors = FALSE
      ))
    }
    data.frame(
      rama = rama,
      n_candidatos = nrow(z),
      n_css_validos = sum(z$ajuste_css_ok, na.rm = TRUE),
      n_ml_validos = sum(z$ajuste_ml_ok %in% TRUE, na.rm = TRUE),
      n_raices_admisibles = sum(z$raices_ok %in% TRUE, na.rm = TRUE),
      n_ljung_box_ok = sum(z$ljung_box_ok %in% TRUE, na.rm = TRUE),
      n_diagnostico_residual_basico_ok = sum(
        z$diagnostico_residual_basico_ok %in% TRUE, na.rm = TRUE
      ),
      mejor_BIC_CSS = if (any(is.finite(z$BIC))) {
        z$modelo[which.min(z$BIC)]
      } else NA_character_,
      mejor_AIC_CSS = if (any(is.finite(z$AIC))) {
        z$modelo[which.min(z$AIC)]
      } else NA_character_,
      error = if (is.null(cmp$error)) "" else cmp$error,
      stringsAsFactors = FALSE
    )
  }))

  list(
    estado = "etapas_4_5_completadas",
    fecha_ejecucion = Sys.time(),
    decisiones = decisiones_sarimax,
    lambda = resultado$boxcox$lambda_usado,
    d = resultado$d,
    D = as.integer(decisiones_sarimax$D),
    periodo = resultado$frecuencia,
    fechas = resultado$datos$fechas,
    etapa4 = list(
      matrices_xreg = matrices,
      identificaciones = identificaciones
    ),
    etapa5 = list(
      comparaciones_por_D = comparaciones,
      resumen_modelos = resumen_modelos,
      finalistas_por_D = finalistas,
      resumen_ramas = resumen_ramas
    )
  )
}

#' Exportar los resultados de las etapas 4 y 5 a salidas/ y figs/
#' @param resultado_sarimax Objeto devuelto por ejecutar_etapas_4_5_sarimax().
#' @param raiz Ruta raíz del proyecto.
exportar_resultados_sarimax <- function(resultado_sarimax, raiz) {
  carpeta <- file.path(raiz, "salidas")
  figuras <- file.path(raiz, "figs")
  dir.create(carpeta, recursive = TRUE, showWarnings = FALSE)
  dir.create(figuras, recursive = TRUE, showWarnings = FALSE)
  escribir <- function(x, nombre) {
    if (is.null(x) || !is.data.frame(x) && !is.matrix(x)) return(invisible(NULL))
    utils::write.csv(x, file.path(carpeta, paste0(nombre, ".csv")),
                     row.names = FALSE, fileEncoding = "UTF-8")
    invisible(NULL)
  }

  escribir(resultado_sarimax$etapa4$matrices_xreg$resumen,
           "etapa4_resumen_xreg_sarimax")
  escribir(resultado_sarimax$etapa4$matrices_xreg$detalle_columnas,
           "etapa4_detalle_xreg_sarimax")
  for (rama in names(resultado_sarimax$etapa4$matrices_xreg$ramas)) {
    escribir(resultado_sarimax$etapa4$matrices_xreg$ramas[[rama]]$xreg,
             paste0("etapa4_xreg_modelo_sarimax_", rama))
    id <- resultado_sarimax$etapa4$identificaciones[[rama]]
    escribir(id$coeficientes_preliminares,
             paste0("etapa4_coeficientes_preliminares_", rama))
    escribir(id$serie_residuos, paste0("etapa4_residuos_preliminares_", rama))
    escribir(id$eacf_simbolos, paste0("etapa4_eacf_simbolos_", rama))
    escribir(id$eacf_valores, paste0("etapa4_eacf_valores_", rama))
    escribir(id$candidatos$diagnostico_ventanas,
             paste0("etapa4_ventanas_eacf_", rama))
    escribir(id$candidatos$pares_eacf, paste0("etapa4_pares_eacf_", rama))
    escribir(id$candidatos$tabla_estacional,
             paste0("etapa4_acf_pacf_estacional_", rama))
    escribir(id$candidatos$rejilla_estacional,
             paste0("etapa4_rejilla_estacional_", rama))
    escribir(id$candidatos$candidatos,
             paste0("etapa4_candidatos_sarimax_", rama))

    archivo_figura <- file.path(figuras,
      paste0("etapa4_acf_pacf_residuos_sarimax_", rama, ".png"))
    grDevices::png(archivo_figura, width = 1200, height = 650, res = 120)
    tryCatch(
      graficar_acf_pacf(id$residuos, lag_max = min(4L * resultado_sarimax$periodo,
                                                  length(id$residuos) - 1L),
                        titulo = paste("Residuos SARIMAX", rama)),
      finally = grDevices::dev.off()
    )
  }

  escribir(resultado_sarimax$etapa5$resumen_ramas,
           "etapa5_resumen_ramas_sarimax")
  escribir(resultado_sarimax$etapa5$resumen_modelos,
           "etapa5_comparacion_diagnosticos_sarimax")
  escribir(resultado_sarimax$etapa5$finalistas_por_D,
           "etapa5_finalistas_sarimax")
  for (rama in names(resultado_sarimax$etapa5$comparaciones_por_D)) {
    cmp <- resultado_sarimax$etapa5$comparaciones_por_D[[rama]]
    escribir(cmp$tabla, paste0("etapa5_comparacion_CSS_ML_", rama))
    escribir(cmp$parametros, paste0("etapa5_parametros_", rama))
    escribir(cmp$ljung_box, paste0("etapa5_ljung_box_", rama))
    escribir(cmp$acf_residuos, paste0("etapa5_acf_pacf_residuos_", rama))
    escribir(cmp$normalidad, paste0("etapa5_normalidad_", rama))
    escribir(cmp$raices, paste0("etapa5_raices_", rama))
  }
  invisible(TRUE)
}
