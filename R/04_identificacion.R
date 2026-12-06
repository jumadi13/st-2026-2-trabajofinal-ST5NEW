# -----------------------------------------------------------------------------
# 04_identificacion.R
# ACF, PACF, EACF y construccion condicionada de candidatos SARIMA.
# -----------------------------------------------------------------------------

#' Calcular ACF, PACF y EACF muestrales
#'
#' La EACF identifica pares regulares (p,q) plausibles. La parte estacional se
#' restringe por las autocorrelaciones y autocorrelaciones parciales en s, 2s y
#' 3s. La funcion no genera por si sola una rejilla fija de 96 modelos.
#'
#' @param serie Serie ya diferenciada.
#' @param lag_max Rezago maximo para ACF y PACF.
#' @param ar_max Orden AR maximo de la EACF.
#' @param ma_max Orden MA maximo de la EACF.
#' @return Lista con ACF/PACF, matrices EACF numerica y simbolica.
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
  eacf_mat <- as.matrix(eacf_obj$eacf)
  eacf_simbolos <- if (!is.null(eacf_obj$symbol)) {
    as.matrix(eacf_obj$symbol)
  } else {
    # Compatibilidad con versiones que solo devuelvan la matriz numerica.
    limite <- 2 / sqrt(length(x))
    ifelse(abs(eacf_mat) <= limite, "o", "x")
  }

  list(
    acf = acf_obj,
    pacf = pacf_obj,
    eacf = eacf_mat,
    eacf_simbolos = eacf_simbolos,
    banda_aproximada = 1.96 / sqrt(length(x)),
    n = length(x),
    lag_max = lag_max,
    ar_max = ar_max,
    ma_max = ma_max
  )
}

#' Construir candidatos SARIMA a partir del triangulo de la EACF
#'
#' La EACF sugiere el par regular (p,q) en el vertice superior izquierdo de
#' un triangulo de celdas no significativas (o). Se evalua cada vertice posible
#' y se conserva la frontera de vertices plausibles. La parte estacional se
#' restringe por ACF/PACF en s, 2s y 3s.
#'
#' @param identificacion Resultado de identificar_serie().
#' @param serie Serie estacionaria usada para calcular ACF/PACF estacionales.
#' @param periodo Periodo estacional.
#' @param pares_eacf_override Pares (p,q) definidos manualmente; NULL usa EACF.
#' @param max_orden_estacional Maximo P/Q permitido por el filtro estacional.
#' @param cobertura_minima Proporcion minima de celdas o en el triangulo EACF.
#' @param minimo_filas Numero minimo de filas requeridas en el triangulo.
#' @return Lista con pares regulares, diagnostico EACF, limites y candidatos.
construir_candidatos_eacf <- function(identificacion, serie,
                                      periodo = stats::frequency(serie),
                                      pares_eacf_override = NULL,
                                      max_orden_estacional = 2L,
                                      cobertura_minima = 0.80,
                                      minimo_filas = 3L) {
  validar_entero <- function(x, nombre, minimo = 0L) {
    if (length(x) != 1L || is.na(x) || !is.finite(x) ||
        x < minimo || x != as.integer(x)) {
      stop("'", nombre, "' debe ser un entero >= ", minimo, ".", call. = FALSE)
    }
    as.integer(x)
  }
  periodo <- validar_entero(periodo, "periodo", 2L)
  max_orden_estacional <- validar_entero(max_orden_estacional,
                                          "max_orden_estacional", 0L)
  minimo_filas <- validar_entero(minimo_filas, "minimo_filas", 2L)
  if (length(cobertura_minima) != 1L || !is.finite(cobertura_minima) ||
      cobertura_minima <= 0 || cobertura_minima > 1) {
    stop("'cobertura_minima' debe estar en (0, 1].", call. = FALSE)
  }

  if (!is.null(pares_eacf_override)) {
    pares <- as.data.frame(pares_eacf_override)
    if (!all(c("p", "q") %in% names(pares))) {
      stop("'pares_eacf_override' debe tener columnas p y q.", call. = FALSE)
    }
    pares <- pares[, c("p", "q"), drop = FALSE]
    for (nm in c("p", "q")) {
      valor <- suppressWarnings(as.numeric(as.character(pares[[nm]])))
      if (any(!is.finite(valor)) || any(valor < 0) || any(valor != round(valor))) {
        stop("Los pares EACF manuales deben ser enteros finitos no negativos.",
             call. = FALSE)
      }
      pares[[nm]] <- as.integer(valor)
    }
    if (!nrow(pares)) stop("'pares_eacf_override' no puede estar vacio.", call. = FALSE)
    pares <- unique(pares)
    diagnostico_triangulos <- data.frame()
    origen_pares <- "Pares (p,q) definidos manualmente despues de revisar EACF"
  } else {
    simbolos_originales <- identificacion$eacf_simbolos
    simbolos <- as.matrix(simbolos_originales)
    if (is.null(dim(simbolos)) || any(dim(simbolos) == 0L)) {
      stop("No se obtuvo la matriz simbolica de EACF.", call. = FALSE)
    }
    simbolos <- tolower(trimws(as.character(simbolos)))
    dim(simbolos) <- dim(simbolos_originales)
    no_significativas <- simbolos %in% c("o", "0")

    nombres_fila <- rownames(simbolos_originales)
    nombres_col <- colnames(simbolos_originales)
    p_grid <- if (!is.null(nombres_fila)) suppressWarnings(as.integer(nombres_fila)) else
      seq_len(nrow(simbolos)) - 1L
    q_grid <- if (!is.null(nombres_col)) suppressWarnings(as.integer(nombres_col)) else
      seq_len(ncol(simbolos)) - 1L
    if (anyNA(p_grid)) p_grid <- seq_len(nrow(simbolos)) - 1L
    if (anyNA(q_grid)) q_grid <- seq_len(ncol(simbolos)) - 1L

    # En la EACF teorica de ARMA(p,q), el triangulo de o comienza en (p,q):
    # fila p+k y columnas q+k, q+k+1, ... . Se admite una pequena fraccion
    # de celdas discordantes para no descartar triangulos por ruido muestral.
    vertices <- expand.grid(i = seq_len(nrow(simbolos)),
                            j = seq_len(ncol(simbolos)))
    triangulos <- lapply(seq_len(nrow(vertices)), function(k) {
      i0 <- vertices$i[k]
      j0 <- vertices$j[k]
      n_filas <- min(nrow(simbolos) - i0 + 1L,
                     ncol(simbolos) - j0 + 1L)
      if (n_filas < minimo_filas) return(NULL)
      celdas <- do.call(rbind, lapply(seq_len(n_filas), function(h) {
        fila <- i0 + h - 1L
        inicio_col <- j0 + h - 1L
        columnas <- seq.int(inicio_col, ncol(simbolos))
        data.frame(fila = rep(fila, length(columnas)), columna = columnas)
      }))
      cobertura <- mean(no_significativas[
        cbind(celdas$fila, celdas$columna)
      ])
      data.frame(
        p = p_grid[i0], q = q_grid[j0],
        cobertura = cobertura, n_celdas = nrow(celdas),
        n_filas = n_filas,
        triangulo_completo = cobertura == 1,
        stringsAsFactors = FALSE
      )
    })
    triangulos <- Filter(Negate(is.null), triangulos)
    if (!length(triangulos)) {
      stop(paste0(
        "La tabla EACF no tiene triangulos suficientemente extensos. ",
        "Revise la matriz y defina pares_eacf manualmente en config/decisiones_analisis.R."
      ), call. = FALSE)
    }
    diagnostico_triangulos <- do.call(rbind, triangulos)
    admisibles <- diagnostico_triangulos[
      diagnostico_triangulos$cobertura >= cobertura_minima, , drop = FALSE
    ]
    if (!nrow(admisibles)) {
      # No se afirma que haya un vertice concluyente: se conservan hasta tres
      # alternativas exploratorias con mayor cobertura para revision manual.
      admisibles <- diagnostico_triangulos[
        order(-diagnostico_triangulos$cobertura,
              diagnostico_triangulos$p + diagnostico_triangulos$q,
              diagnostico_triangulos$p, diagnostico_triangulos$q), , drop = FALSE
      ]
      admisibles <- head(admisibles, 3L)
      origen_pares <- paste0(
        "Alternativas exploratorias: ningun triangulo alcanzo cobertura ",
        format(cobertura_minima), "; revisar EACF y ajustar manualmente si procede"
      )
    } else {
      # Quitar vertices dominados por otro triangulo que comienza con menor
      # o igual p y q. Pueden sobrevivir varias esquinas no comparables.
      no_dominado <- vapply(seq_len(nrow(admisibles)), function(i) {
        !any(admisibles$p <= admisibles$p[i] &
               admisibles$q <= admisibles$q[i] &
               (admisibles$p < admisibles$p[i] |
                  admisibles$q < admisibles$q[i]))
      }, logical(1))
      admisibles <- admisibles[no_dominado, , drop = FALSE]
      admisibles <- admisibles[order(admisibles$p + admisibles$q,
                                     admisibles$p, admisibles$q), , drop = FALSE]
      origen_pares <- paste0(
        "Vertices no dominados de triangulos EACF con cobertura >= ",
        format(cobertura_minima)
      )
    }
    pares <- unique(admisibles[, c("p", "q"), drop = FALSE])
    rownames(pares) <- NULL
  }

  max_lag <- min(3L * periodo, length(serie) - 1L)
  rezagos_estacionales <- periodo * seq_len(max(0L, floor(max_lag / periodo)))
  tabla_estacional <- if (length(rezagos_estacionales)) {
    resumen_acf_pacf(serie, rezagos_estacionales)
  } else data.frame()

  ordenes_significativos <- function(columna) {
    if (!nrow(tabla_estacional)) return(0L)
    posiciones <- which(tabla_estacional[[columna]])
    if (!length(posiciones)) return(0L)
    min(max_orden_estacional, max(posiciones))
  }
  P_max <- ordenes_significativos("PACF_significativa")
  Q_max <- ordenes_significativos("ACF_significativa")
  P_vals <- seq.int(0L, P_max)
  Q_vals <- seq.int(0L, Q_max)

  candidatos <- merge(pares, expand.grid(P = P_vals, Q = Q_vals),
                      by = NULL, sort = FALSE)
  candidatos <- unique(candidatos[, c("p", "q", "P", "Q"), drop = FALSE])
  candidatos <- candidatos[order(candidatos$p + candidatos$q +
                                    candidatos$P + candidatos$Q,
                                  candidatos$p, candidatos$q,
                                  candidatos$P, candidatos$Q), , drop = FALSE]
  rownames(candidatos) <- NULL

  list(
    pares_eacf = pares,
    origen_pares = origen_pares,
    diagnostico_triangulos = diagnostico_triangulos,
    tabla_estacional = tabla_estacional,
    P_max = P_max,
    Q_max = Q_max,
    P_vals = P_vals,
    Q_vals = Q_vals,
    candidatos = candidatos,
    numero_candidatos = nrow(candidatos),
    cobertura_minima = cobertura_minima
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
