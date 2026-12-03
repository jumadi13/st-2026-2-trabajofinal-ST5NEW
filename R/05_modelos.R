# -----------------------------------------------------------------------------
# 05_modelos.R
# Estimacion SARIMA por maxima verosimilitud y seleccion por AICc/BIC.
# -----------------------------------------------------------------------------

#' Ajustar un modelo SARIMA con posibles regresores de intervencion
#' @param serie Serie transformada en niveles.
#' @param p,d,q Orden regular.
#' @param P,D,Q Orden estacional.
#' @param periodo Periodo estacional (7 para ciclo semanal).
#' @param xreg Matriz opcional de regresores externos.
#' @param metodo Metodo de estimacion, por defecto maxima verosimilitud.
#' @return Objeto de clase Arima.
ajustar_modelo <- function(serie, p, d, q, P = 0, D = 0, Q = 0,
                           periodo = stats::frequency(serie), xreg = NULL,
                           metodo = "ML") {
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
    include.constant = FALSE
  )
}

#' Extraer criterios de informacion de un modelo
#' @param modelo Modelo ajustado con forecast::Arima.
#' @return Una fila con log-verosimilitud, numero de parametros y criterios.
criterios <- function(modelo) {
  ll <- stats::logLik(modelo)
  n_ll <- attr(ll, "nobs")
  if (is.null(n_ll)) n_ll <- sum(is.finite(stats::residuals(modelo)))
  data.frame(
    logLik = as.numeric(ll),
    parametros = attr(ll, "df"),
    n = as.numeric(n_ll),
    AIC = as.numeric(modelo$aic),
    AICc = as.numeric(modelo$aicc),
    BIC = as.numeric(modelo$bic)
  )
}

#' Generar y comparar una rejilla declarada de modelos SARIMA
#'
#' Todos los candidatos comparten la serie, lambda, d, D, periodo y regresores.
#' Los modelos se estiman por maxima verosimilitud y se ordenan por BIC.
#'
#' @param serie Serie transformada en niveles.
#' @param d Diferencia regular fijada.
#' @param D Diferencia estacional fijada.
#' @param periodo Periodo estacional.
#' @param xreg Regresores que se mantienen en todos los candidatos.
#' @param p_vals,q_vals,P_vals,Q_vals Valores de orden a explorar.
#' @return Lista con tabla comparativa y lista de ajustes.
comparar_modelos <- function(serie, d, D, periodo = stats::frequency(serie),
                              xreg = NULL,
                              p_vals = 0:3, q_vals = 0:3,
                              P_vals = 0:2, Q_vals = 0:1) {
  candidatos <- expand.grid(
    p = p_vals, q = q_vals, P = P_vals, Q = Q_vals,
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  ajustes <- vector("list", nrow(candidatos))
  filas <- vector("list", nrow(candidatos))

  for (i in seq_len(nrow(candidatos))) {
    o <- candidatos[i, ]
    ajuste <- tryCatch(
      ajustar_modelo(serie, p = o$p, d = d, q = o$q,
                     P = o$P, D = D, Q = o$Q,
                     periodo = periodo, xreg = xreg, metodo = "ML"),
      error = function(e) e
    )
    ajustes[[i]] <- if (inherits(ajuste, "error")) NULL else ajuste
    nombre <- sprintf("SARIMA(%d,%d,%d)(%d,%d,%d)[%d]",
                      o$p, d, o$q, o$P, D, o$Q, periodo)

    if (inherits(ajuste, "error")) {
      filas[[i]] <- data.frame(
        modelo = nombre, p = o$p, d = d, q = o$q,
        P = o$P, D = D, Q = o$Q,
        parametros = NA_real_, n = NA_real_, logLik = NA_real_,
        AIC = NA_real_, AICc = NA_real_, BIC = NA_real_,
        ajuste_ok = FALSE, error = conditionMessage(ajuste),
        stringsAsFactors = FALSE
      )
    } else {
      cr <- criterios(ajuste)
      filas[[i]] <- data.frame(
        modelo = nombre, p = o$p, d = d, q = o$q,
        P = o$P, D = D, Q = o$Q,
        parametros = cr$parametros, n = cr$n, logLik = cr$logLik,
        AIC = cr$AIC, AICc = cr$AICc, BIC = cr$BIC,
        ajuste_ok = TRUE, error = "", stringsAsFactors = FALSE
      )
    }
  }

  tabla <- do.call(rbind, filas)
  n_efectivos <- unique(tabla$n[tabla$ajuste_ok & is.finite(tabla$n)])
  if (length(n_efectivos) > 1L) {
    stop("Los candidatos no comparten el mismo tamano de muestra efectiva; no es valido compararlos por BIC.",
         call. = FALSE)
  }
  tabla <- tabla[order(is.na(tabla$BIC), tabla$BIC), , drop = FALSE]
  rownames(tabla) <- NULL
  indices_validos <- which(vapply(ajustes, function(x) !is.null(x), logical(1)))
  if (length(indices_validos) == 0L) {
    stop("Ninguno de los candidatos pudo estimarse.", call. = FALSE)
  }
  bic_validos <- vapply(ajustes[indices_validos], function(x) {
    valor <- x$bic
    if (length(valor) != 1L || !is.finite(valor)) Inf else as.numeric(valor)
  }, numeric(1))
  if (!any(is.finite(bic_validos))) {
    stop("Los candidatos ajustados no produjeron valores BIC finitos.",
         call. = FALSE)
  }
  indice_mejor <- indices_validos[which.min(bic_validos)]

  list(
    tabla = tabla,
    candidatos = candidatos,
    ajustes = ajustes,
    indice_mejor = indice_mejor,
    mejor_modelo = ajustes[[indice_mejor]],
    protocolo = list(
      metodo = "ML",
      d = d, D = D, periodo = periodo,
      p = range(p_vals), q = range(q_vals),
      P = range(P_vals), Q = range(Q_vals),
      numero_candidatos = nrow(candidatos),
      numero_estimados = length(indices_validos)
    )
  )
}

#' Examinar sobreajuste agregando un parametro por componente
#'
#' Se compara el modelo seleccionado con cuatro variantes, cada una con un
#' parametro adicional AR, MA, AR estacional o MA estacional. Se reporta el
#' estadistico estimacion/error estandar del parametro agregado.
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
