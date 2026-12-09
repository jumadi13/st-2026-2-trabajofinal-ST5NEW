# -----------------------------------------------------------------------------
# 05_modelos.R
# Criterios en muestra comun (CSS) y estimacion ML de dos finalistas distintos.
# Si AIC y BIC coinciden, el segundo finalista se toma por el siguiente BIC.
# -----------------------------------------------------------------------------

#' Combinar matrices de regresores conservando dimensiones y nombres
#' @param ... Matrices de regresores o NULL.
#' @return Matriz combinada o NULL.
combinar_xreg <- function(...) {
  entradas <- Filter(Negate(is.null), list(...))
  if (!length(entradas)) return(NULL)
  matrices <- lapply(entradas, function(x) {
    m <- as.matrix(x)
    storage.mode(m) <- "double"
    if (is.null(colnames(m))) {
      colnames(m) <- paste0("xreg", seq_len(ncol(m)))
    }
    if (any(!is.finite(m))) {
      stop("Los regresores contienen valores no finitos.", call. = FALSE)
    }
    m
  })
  n <- nrow(matrices[[1]])
  if (any(vapply(matrices, nrow, integer(1)) != n)) {
    stop("Todos los regresores deben tener el mismo numero de filas.", call. = FALSE)
  }
  nombres <- unlist(lapply(matrices, colnames), use.names = FALSE)
  if (anyDuplicated(nombres)) {
    stop("Los nombres de los regresores deben ser unicos.", call. = FALSE)
  }
  do.call(cbind, matrices)
}

#' Construir el regresor determinista asociado a la media o deriva
#'
#' Con d + D = 0 se usa una columna constante que representa la media de la
#' serie estacionaria. Con d + D = 1 se usa una tendencia lineal, cuya
#' diferencia es una constante en la serie W_t. Con
#' d + D >= 2 no se incluye por defecto porque impondria un polinomio de grado
#' al menos dos en niveles.
#'
#' @param n Numero de observaciones.
#' @param d Diferencia regular.
#' @param D Diferencia estacional.
#' @param incluir Incluir el componente determinista.
#' @return Matriz de una columna o NULL.
crear_xreg_constante <- function(n, d, D, incluir = FALSE) {
  if (!isTRUE(incluir)) return(NULL)
  if (length(n) != 1L || is.na(n) || n < 1L || n != as.integer(n)) {
    stop("'n' debe ser un entero positivo.", call. = FALSE)
  }
  if (d + D >= 2L) {
    stop("Con d + D >= 2 la clase 20 omite la constante por defecto; no se admite una constante polinomial automatica.",
         call. = FALSE)
  }
  if (d + D == 0L) {
    x <- matrix(1, nrow = as.integer(n), ncol = 1L)
    colnames(x) <- "constante"
  } else {
    x <- matrix(seq_len(as.integer(n)), nrow = as.integer(n), ncol = 1L)
    colnames(x) <- "deriva"
  }
  x
}

#' Decidir si el modelo requiere media o deriva siguiendo el paso 4 de clase 20
#'
#' Si d + D >= 2 no se incluye por defecto. Para d + D < 2 se usa el error
#' estandar de la media (SW) con h = s + 1. Si el factor estimado no es
#' positivo, se recurre al estadistico t de la constante en un modelo ARIMA
#' de referencia. La decision puede sobrescribirse manualmente.
#'
#' @param serie Serie usada para el calculo SW, ya corregida por efectos conocidos.
#' @param serie_modelo Serie sobre la que se estima el modelo de referencia.
#' @param d Diferencia regular.
#' @param D Diferencia estacional.
#' @param periodo Periodo estacional.
#' @param modelo_referencia Modelo provisional para la alternativa t.
#' @param xreg_modelo Regresores conocidos que deben permanecer en el ajuste.
#' @param manual NULL para regla del curso, o TRUE/FALSE para imponer decision.
#' @return Lista con decision, estadistico, metodo y error estandar.
decidir_constante <- function(serie, d, D, periodo,
                              serie_modelo = serie,
                              modelo_referencia = NULL,
                              xreg_modelo = NULL,
                              manual = NULL) {
  if (!is.null(manual) &&
      (length(manual) != 1L || is.na(manual) || !is.logical(manual))) {
    stop("'manual' debe ser TRUE, FALSE o NULL.", call. = FALSE)
  }
  if (isTRUE(manual) && d + D >= 2L) {
    stop("La clase 20 omite la constante por defecto cuando d + D >= 2; revise los ordenes antes de forzarla.",
         call. = FALSE)
  }
  if (!is.null(manual)) {
    return(list(
      incluir = isTRUE(manual), metodo = "Decision manual del analista",
      estadistico = NA_real_, error_estandar = NA_real_, factor_SW = NA_real_,
      h = as.integer(periodo) + 1L,
      explicacion = if (isTRUE(manual)) "El analista solicita incluir constante/deriva" else
        "El analista solicita omitir constante/deriva"
    ))
  }
  if (d + D >= 2L) {
    return(list(
      incluir = FALSE, metodo = "Regla de clase 20: d + D >= 2",
      estadistico = NA_real_, error_estandar = NA_real_, factor_SW = NA_real_,
      h = as.integer(periodo) + 1L,
      explicacion = "No se incluye constante porque impondria un polinomio de grado d + D"
    ))
  }

  w <- as.numeric(aplicar_diferencias(serie, d = d, D = D,
                                       periodo = periodo))
  w <- w[is.finite(w)]
  n <- length(w)
  h <- min(as.integer(periodo) + 1L, n - 1L)
  if (n < max(30L, h + 5L)) {
    stop("No hay suficientes observaciones para decidir la constante con SW.",
         call. = FALSE)
  }
  ac <- as.numeric(stats::acf(w, lag.max = h, plot = FALSE)$acf)[-1L]
  factor_SW <- 1 + 2 * sum(ac[seq_len(h)])
  gamma0 <- mean((w - mean(w))^2)

  if (is.finite(factor_SW) && factor_SW > 0 && gamma0 > 0) {
    error_estandar <- sqrt(gamma0 * factor_SW / n)
    estadistico <- mean(w) / error_estandar
    if (!is.finite(estadistico)) {
      stop("El estadistico SW no es finito; revise manualmente la constante.",
           call. = FALSE)
    }
    incluir <- abs(estadistico) > 2
    return(list(
      incluir = incluir, metodo = "SW, h = s + 1",
      estadistico = as.numeric(estadistico),
      error_estandar = as.numeric(error_estandar), factor_SW = factor_SW,
      h = h,
      explicacion = if (incluir) {
        if (d + D == 0L) "|media/SE_SW| > 2: se incluye una media distinta de cero" else
          "|media/SE_SW| > 2: se incluye deriva"
      } else {
        if (d + D == 0L) "|media/SE_SW| <= 2: no se incluye una media distinta de cero" else
          "|media/SE_SW| <= 2: no se incluye deriva"
      }
    ))
  }

  if (is.null(modelo_referencia)) {
    stop(paste0(
      "El factor SW no es positivo y no hay modelo de referencia para la prueba t. ",
      "Revise los candidatos o especifique incluir_constante en config/decisiones_analisis.R."
    ), call. = FALSE)
  }
  if (!requireNamespace("forecast", quietly = TRUE)) {
    stop("Instale 'forecast' para evaluar la constante con un modelo de referencia.",
         call. = FALSE)
  }
  orden <- as.integer(forecast::arimaorder(modelo_referencia))
  if (length(orden) < 6L) stop("No se pudo extraer el orden del modelo de referencia.")
  xreg_constante <- crear_xreg_constante(
    n = length(serie_modelo), d = d, D = D, incluir = TRUE
  )
  xreg_total <- combinar_xreg(xreg_modelo, xreg_constante)
  fit <- ajustar_modelo(
    serie_modelo, p = orden[1], d = d, q = orden[3],
    P = orden[4], D = D, Q = orden[6],
    periodo = periodo, xreg = xreg_total, metodo = "ML"
  )
  nombre <- if (d + D == 0L) "constante" else "deriva"
  cf <- stats::coef(fit)
  vc <- tryCatch(stats::vcov(fit), error = function(e) NULL)
  if (!(nombre %in% names(cf)) || is.null(vc) ||
      !(nombre %in% rownames(vc)) || !is.finite(vc[nombre, nombre]) ||
      vc[nombre, nombre] <= 0) {
    stop("No se pudo calcular el estadistico t de la constante/deriva del modelo de referencia.",
         call. = FALSE)
  }
  error_estandar <- sqrt(vc[nombre, nombre])
  estadistico <- unname(cf[nombre]) / error_estandar
  incluir <- is.finite(estadistico) && abs(estadistico) > 2
  list(
    incluir = incluir, metodo = "t de la constante en el modelo de referencia",
    estadistico = as.numeric(estadistico),
    error_estandar = as.numeric(error_estandar), factor_SW = factor_SW,
    h = h,
    explicacion = if (incluir) "|t_constante| > 2: se incluye constante/deriva" else
      "|t_constante| <= 2: no se incluye constante/deriva"
  )
}

#' Ajustar un modelo SARIMA con posibles regresores de intervencion
#' @param serie Serie transformada en niveles.
#' @param p,d,q Orden regular.
#' @param P,D,Q Orden estacional.
#' @param periodo Periodo estacional.
#' @param xreg Matriz opcional de regresores externos.
#' @param metodo Metodo de estimacion.
#' @param ... Argumentos adicionales para forecast::Arima.
#' @return Objeto de clase Arima.
ajustar_modelo <- function(serie, p, d, q, P = 0, D = 0, Q = 0,
                           periodo = stats::frequency(serie), xreg = NULL,
                           metodo = "ML", ...) {
  orden <- c(p, d, q)
  orden_estacional <- c(P, D, Q)
  if (any(!is.finite(c(orden, orden_estacional))) ||
      any(c(orden, orden_estacional) < 0) ||
      any(c(orden, orden_estacional) != as.integer(c(orden, orden_estacional)))) {
    stop("Los ordenes SARIMA deben ser enteros no negativos.", call. = FALSE)
  }
  if (!requireNamespace("forecast", quietly = TRUE)) {
    stop("Instale el paquete 'forecast'.", call. = FALSE)
  }
  forecast::Arima(
    serie,
    order = as.integer(orden),
    seasonal = list(order = as.integer(orden_estacional), period = periodo),
    xreg = xreg,
    method = metodo,
    include.constant = FALSE,
    ...
  )
}

#' Comparar candidatos mediante criterios CSS sobre una muestra comun
#'
#' Los criterios se calculan despues de excluir el mismo conjunto inicial de
#' residuos para todos los candidatos. Se sigue la formula del curso:
#' AIC=N log(s2)+2M y BIC=N log(s2)+M log(N). Despues se reestiman por ML
#' exacta solamente el mejor candidato por BIC y el mejor por AIC. Si ambos
#' criterios coinciden, se añade el siguiente candidato por BIC como contraste.
#'
#' @param serie Serie transformada en niveles.
#' @param d Diferencia regular fijada.
#' @param D Diferencia estacional fijada.
#' @param periodo Periodo estacional.
#' @param xreg Regresores mantenidos en todos los candidatos.
#' @param candidatos Data frame con columnas p,q,P,Q. Si NULL se usa la rejilla.
#' @param p_vals,q_vals,P_vals,Q_vals Rejilla de compatibilidad cuando no hay candidatos.
#' @param mostrar_progreso Mostrar avance.
#' @param cada Frecuencia de los mensajes de progreso.
#' @return Tabla CSS, finalistas ML y ajustes correspondientes.
comparar_modelos <- function(serie, d, D, periodo = stats::frequency(serie),
                              xreg = NULL, candidatos = NULL,
                              p_vals = 0:3, q_vals = 0:3,
                              P_vals = 0:2, Q_vals = 0:1,
                              mostrar_progreso = TRUE, cada = 12L,
                              criterios_ml = c("BIC", "AIC"),
                              parametros_adicionales = 0L) {
  if (is.null(candidatos)) {
    candidatos <- expand.grid(p = p_vals, q = q_vals, P = P_vals, Q = Q_vals,
                              KEEP.OUT.ATTRS = FALSE,
                              stringsAsFactors = FALSE)
  } else {
    candidatos <- as.data.frame(candidatos)
    if (!all(c("p", "q", "P", "Q") %in% names(candidatos))) {
      stop("'candidatos' debe contener las columnas p, q, P y Q.", call. = FALSE)
    }
    candidatos <- candidatos[, c("p", "q", "P", "Q"), drop = FALSE]
  }
  for (nm in c("p", "q", "P", "Q")) {
    valor <- suppressWarnings(as.numeric(as.character(candidatos[[nm]])))
    if (any(!is.finite(valor)) || any(valor < 0) || any(valor != round(valor))) {
      stop("La lista de candidatos contiene ordenes que no son enteros no negativos.",
           call. = FALSE)
    }
    candidatos[[nm]] <- as.integer(valor)
  }
  if (!nrow(candidatos) || anyNA(as.matrix(candidatos)) ||
      any(as.matrix(candidatos) < 0L)) {
    stop("La lista de candidatos SARIMA esta vacia o contiene ordenes invalidos.",
         call. = FALSE)
  }
  candidatos <- unique(candidatos)
  rownames(candidatos) <- NULL

  if (length(cada) != 1L || is.na(cada) || cada < 1L || cada != as.integer(cada)) {
    stop("'cada' debe ser un entero positivo.", call. = FALSE)
  }
  criterios_ml <- unique(as.character(criterios_ml))
  if (!length(criterios_ml) || anyNA(criterios_ml) ||
      any(!criterios_ml %in% c("BIC", "AIC"))) {
    stop("'criterios_ml' debe contener 'BIC', 'AIC' o ambos.", call. = FALSE)
  }
  if (length(parametros_adicionales) != 1L || is.na(parametros_adicionales) ||
      !is.finite(parametros_adicionales) || parametros_adicionales < 0L ||
      parametros_adicionales != as.integer(parametros_adicionales)) {
    stop("'parametros_adicionales' debe ser un entero no negativo.", call. = FALSE)
  }
  parametros_adicionales <- as.integer(parametros_adicionales)
  periodo <- as.integer(periodo)
  c_condicional <- max(candidatos$p + periodo * candidatos$P)
  inicio_comparacion <- proc.time()[["elapsed"]]
  n_candidatos <- nrow(candidatos)
  ajustes_css <- vector("list", n_candidatos)
  residuos_css <- vector("list", n_candidatos)
  filas <- vector("list", n_candidatos)

  if (isTRUE(mostrar_progreso)) {
    message("Modelos: evaluando ", n_candidatos,
            " candidatos sugeridos por identificacion, con CSS y muestra comun.")
  }

  for (i in seq_len(n_candidatos)) {
    if (isTRUE(mostrar_progreso) &&
        (i == 1L || i %% as.integer(cada) == 0L || i == n_candidatos)) {
      message("Modelos: candidato ", i, " de ", n_candidatos, ".")
    }
    o <- candidatos[i, ]
    ajuste <- tryCatch(
      ajustar_modelo(
        serie, p = o$p, d = d, q = o$q,
        P = o$P, D = D, Q = o$Q,
        periodo = periodo, xreg = xreg,
        metodo = "CSS", n.cond = c_condicional
      ),
      error = function(e) e
    )
    if (inherits(ajuste, "error")) {
      ajustes_css[i] <- list(NULL)
    } else {
      ajustes_css[[i]] <- ajuste
    }
    nombre <- sprintf("SARIMA(%d,%d,%d)(%d,%d,%d)[%d]",
                      o$p, d, o$q, o$P, D, o$Q, periodo)
    if (inherits(ajuste, "error")) {
      filas[[i]] <- data.frame(
        modelo = nombre, p = o$p, d = d, q = o$q,
        P = o$P, D = D, Q = o$Q,
        parametros = NA_integer_, parametros_adicionales = parametros_adicionales,
        n = NA_integer_, sigma2 = NA_real_,
        AIC = NA_real_, AICc = NA_real_, BIC = NA_real_,
        ajuste_css_ok = FALSE, error = conditionMessage(ajuste),
        stringsAsFactors = FALSE
      )
      residuos_css[i] <- list(NULL)
    } else {
      e <- as.numeric(stats::residuals(ajuste))
      residuos_css[[i]] <- e
      filas[[i]] <- data.frame(
        modelo = nombre, p = o$p, d = d, q = o$q,
        P = o$P, D = D, Q = o$Q,
        parametros = o$p + o$q + o$P + o$Q +
          (if (is.null(xreg)) 0L else ncol(as.matrix(xreg))) +
          parametros_adicionales,
        parametros_adicionales = parametros_adicionales,
        n = NA_integer_, sigma2 = NA_real_,
        AIC = NA_real_, AICc = NA_real_, BIC = NA_real_,
        ajuste_css_ok = TRUE, error = "",
        stringsAsFactors = FALSE
      )
    }
  }

  indices_css <- which(vapply(ajustes_css, function(x) !is.null(x), logical(1)))
  if (!length(indices_css)) stop("Ningun candidato pudo estimarse por CSS.", call. = FALSE)
  primeros_validos <- vapply(indices_css, function(i) {
    which(is.finite(residuos_css[[i]]) & seq_along(residuos_css[[i]]) > c_condicional)[1]
  }, numeric(1))
  if (anyNA(primeros_validos)) {
    stop("No se pudieron alinear los residuos CSS despues del condicionamiento.",
         call. = FALSE)
  }
  inicio_comun <- max(primeros_validos)
  n_total <- min(vapply(indices_css, function(i) length(residuos_css[[i]]), numeric(1)))
  indices_comunes <- seq.int(inicio_comun, n_total)
  if (length(indices_comunes) < 30L) {
    stop("La muestra comun de residuos CSS es demasiado corta para comparar modelos.",
         call. = FALSE)
  }

  for (i in indices_css) {
    e <- residuos_css[[i]][indices_comunes]
    if (length(e) != length(indices_comunes) || any(!is.finite(e))) {
      filas[[i]]$ajuste_css_ok <- FALSE
      filas[[i]]$error <- "Residuos no comparables en la muestra comun"
      next
    }
    s2 <- mean(e^2)
    M <- as.numeric(filas[[i]]$parametros)
    N <- length(e)
    if (!is.finite(s2) || s2 <= 0 || N <= M + 1) {
      filas[[i]]$ajuste_css_ok <- FALSE
      filas[[i]]$error <- "Varianza residual o grados de libertad invalidos"
      next
    }
    aic <- N * log(s2) + 2 * M
    bic <- N * log(s2) + M * log(N)
    aicc <- aic + 2 * M * (M + 1) / (N - M - 1)
    filas[[i]]$n <- N
    filas[[i]]$sigma2 <- s2
    filas[[i]]$AIC <- aic
    filas[[i]]$AICc <- aicc
    filas[[i]]$BIC <- bic
  }

  tabla <- do.call(rbind, filas)
  tabla <- tabla[order(is.na(tabla$BIC), tabla$BIC), , drop = FALSE]
  rownames(tabla) <- NULL
  validos <- which(tabla$ajuste_css_ok & is.finite(tabla$BIC) & is.finite(tabla$AIC))
  if (!length(validos)) stop("No hay candidatos con criterios CSS finitos.", call. = FALSE)

  id_bic <- validos[which.min(tabla$BIC[validos])]
  id_aic <- validos[which.min(tabla$AIC[validos])]
  # Si AIC y BIC coinciden, el segundo candidato de la rama será el siguiente
  # orden válido por BIC. Si solo existe un candidato válido, se conserva uno.
  criterios_coinciden <- identical(tabla$modelo[id_bic], tabla$modelo[id_aic])
  id_segundo_bic <- NA_integer_
  if (criterios_coinciden) {
    alternativos <- validos[validos != id_bic]
    if (length(alternativos)) {
      id_segundo_bic <- alternativos[which.min(tabla$BIC[alternativos])]
    }
  }
  id_finalista_aic <- if (criterios_coinciden && !is.na(id_segundo_bic)) {
    id_segundo_bic
  } else id_aic
  indices_finalistas <- c(
    if ("BIC" %in% criterios_ml) id_bic,
    if ("AIC" %in% criterios_ml) id_finalista_aic
  )
  etiquetas_finalistas <- unique(tabla$modelo[indices_finalistas])
  ajustes_ml <- stats::setNames(vector("list", length(etiquetas_finalistas)),
                                etiquetas_finalistas)
  for (etiqueta in etiquetas_finalistas) {
    fila <- tabla[match(etiqueta, tabla$modelo), , drop = FALSE]
    ajuste_ml <- tryCatch(
      ajustar_modelo(
        serie, p = fila$p, d = fila$d, q = fila$q,
        P = fila$P, D = fila$D, Q = fila$Q,
        periodo = periodo, xreg = xreg, metodo = "ML"
      ),
      error = function(e) e
    )
    # Un fallo ML en un finalista no debe cancelar la otra rama D ni perder
    # sus resultados CSS. Se conserva el error para mostrarlo en el menu.
    ajustes_ml[[etiqueta]] <- ajuste_ml
  }

  indices_por_criterio <- c(
    if ("BIC" %in% criterios_ml) id_bic,
    if ("AIC" %in% criterios_ml) id_finalista_aic
  )
  criterios_incluidos <- c(
    if ("BIC" %in% criterios_ml) "BIC (menor)",
    if ("AIC" %in% criterios_ml) {
      if (criterios_coinciden && !is.na(id_segundo_bic)) {
        "Segundo BIC (AIC coincide)"
      } else if (criterios_coinciden) {
        "AIC y BIC (unico candidato)"
      } else {
        "AIC (menor)"
      }
    }
  )
  modelos_por_criterio <- stats::setNames(
    tabla$modelo[indices_por_criterio], criterios_incluidos
  )
  modelos_unicos <- unique(unname(modelos_por_criterio))
  criterio_por_modelo <- vapply(modelos_unicos, function(nombre) {
    paste(names(modelos_por_criterio)[modelos_por_criterio == nombre],
          collapse = " y ")
  }, character(1))
  indices_unicos <- match(modelos_unicos, tabla$modelo)
  finalistas <- data.frame(
    criterio = unname(criterio_por_modelo),
    modelo = modelos_unicos,
    BIC = tabla$BIC[indices_unicos],
    AIC = tabla$AIC[indices_unicos],
    stringsAsFactors = FALSE
  )
  finalistas$ajuste_ml_ok <- vapply(finalistas$modelo,
                                    function(z) !is.null(ajustes_ml[[z]]) &&
                                      !inherits(ajustes_ml[[z]], "error"),
                                    logical(1))

  tiempo <- proc.time()[["elapsed"]] - inicio_comparacion
  if (isTRUE(mostrar_progreso)) {
    message("Modelos: criterios CSS calculados en muestra comun (N = ",
            length(indices_comunes), "; c = ", c_condicional,
            "). Finalistas reestimados por ML: ", length(ajustes_ml), ".")
  }

  list(
    tabla = tabla,
    candidatos = candidatos,
    ajustes_css = stats::setNames(ajustes_css, vapply(seq_len(nrow(candidatos)),
      function(i) sprintf("SARIMA(%d,%d,%d)(%d,%d,%d)[%d]",
        candidatos$p[i], d, candidatos$q[i], candidatos$P[i], D,
        candidatos$Q[i], periodo), character(1))),
    ajustes_ml = ajustes_ml,
    finalistas = finalistas,
    indice_mejor = match(tabla$modelo[id_bic], names(ajustes_ml)),
    mejor_modelo = if (inherits(ajustes_ml[[tabla$modelo[id_bic]]], "error")) NULL else
      ajustes_ml[[tabla$modelo[id_bic]]],
    mejor_modelo_BIC = tabla$modelo[id_bic],
    mejor_modelo_AIC = if ("AIC" %in% criterios_ml) tabla$modelo[id_aic] else NA_character_,
    modelo_contraste_AIC = if ("AIC" %in% criterios_ml) tabla$modelo[id_finalista_aic] else NA_character_,
    criterios_coinciden = criterios_coinciden,
    segundo_modelo_BIC = if (criterios_coinciden) tabla$modelo[id_segundo_bic] else NA_character_,
    criterios_ml_estimados = criterios_ml,
    protocolo = list(
      metodo_criterios = "CSS sobre muestra comun",
      metodo_finalistas = "Maxima verosimilitud exacta (ML)",
      d = d, D = D, periodo = periodo,
      c_condicional = c_condicional,
      inicio_muestra_comun = inicio_comun,
      n_muestra_comun = length(indices_comunes),
      numero_candidatos = nrow(candidatos),
      numero_estimados = length(indices_css),
      numero_finalistas_ML = length(ajustes_ml),
      criterios_coinciden = criterios_coinciden,
      segundo_modelo_BIC = if (criterios_coinciden) tabla$modelo[id_segundo_bic] else NA_character_,
      parametros_adicionales = parametros_adicionales,
      criterios_ml_estimados = criterios_ml,
      tiempo_segundos = tiempo
    )
  )
}

#' Examinar sobreajuste agregando un parametro por componente
#'
#' Se compara el modelo elegido con cuatro variantes, cada una con un parametro
#' adicional AR, MA, AR estacional o MA estacional.
#'
#' @param modelo Modelo seleccionado.
#' @param serie Serie usada para estimar.
#' @param xreg Regresores mantenidos en todos los ajustes.
#' @return Tabla de parametros agregados y sus estadisticos.
sobreajuste <- function(modelo, serie, xreg = NULL) {
  if (!requireNamespace("forecast", quietly = TRUE)) {
    stop("Instale el paquete 'forecast'.", call. = FALSE)
  }
  orden <- as.integer(forecast::arimaorder(modelo))
  if (length(orden) < 6L) stop("No fue posible extraer el orden del modelo.")
  s <- stats::frequency(serie)
  pruebas <- list(
    list(nombre = "AR regular", p = orden[1] + 1L, q = orden[3],
         P = orden[4], Q = orden[6], parametro = paste0("ar", orden[1] + 1L)),
    list(nombre = "MA regular", p = orden[1], q = orden[3] + 1L,
         P = orden[4], Q = orden[6], parametro = paste0("ma", orden[3] + 1L)),
    list(nombre = "AR estacional", p = orden[1], q = orden[3],
         P = orden[4] + 1L, Q = orden[6], parametro = paste0("sar", orden[4] + 1L)),
    list(nombre = "MA estacional", p = orden[1], q = orden[3],
         P = orden[4], Q = orden[6] + 1L, parametro = paste0("sma", orden[6] + 1L))
  )

  filas <- lapply(pruebas, function(pr) {
    fit <- tryCatch(
      ajustar_modelo(serie, p = pr$p, d = orden[2], q = pr$q,
                     P = pr$P, D = orden[5], Q = pr$Q,
                     periodo = s, xreg = xreg, metodo = "ML"),
      error = function(e) NULL
    )
    if (is.null(fit) || !(pr$parametro %in% names(stats::coef(fit)))) {
      return(data.frame(componente = pr$nombre, parametro = pr$parametro,
                        estimacion = NA_real_, error_estandar = NA_real_,
                        estadistico = NA_real_, valor_p = NA_real_,
                        stringsAsFactors = FALSE))
    }
    estimacion <- unname(stats::coef(fit)[pr$parametro])
    ee <- sqrt(diag(stats::vcov(fit)))[pr$parametro]
    estadistico <- as.numeric(estimacion / ee)
    data.frame(
      componente = pr$nombre, parametro = pr$parametro,
      estimacion = estimacion, error_estandar = as.numeric(ee),
      estadistico = estadistico,
      valor_p = 2 * stats::pnorm(-abs(estadistico)),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, filas)
}
