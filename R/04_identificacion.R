# -----------------------------------------------------------------------------
# 04_identificacion.R
# ACF, PACF, EACF y construccion condicionada de candidatos SARIMA.
# -----------------------------------------------------------------------------

#' Calcular ACF, PACF y EACF muestrales
#'
#' Calcula las funciones ACF y PACF y la matriz EACF muestral para la serie.
#' Conserva las representaciones numerica y simbolica de la EACF, junto con
#' los metadatos de la muestra y la banda de referencia aproximada.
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

#' Construir candidatos SARIMA a partir de la regla EACF de clase
#'
#' Se recorren ventanas de 4 x 6 de la matriz EACF y se evalua el triangulo
#' de ceros cuyo vertice superior izquierdo propone (p,q). Solo se cuentan
#' las X dentro de ese triangulo escalonado, no las celdas inferiores a su
#' izquierda. Primero se admiten vertices con como maximo una X. Si no existe
#' ninguno, se seleccionan hasta dos con el menor conteo triangular de X; los
#' empates se resuelven por menor p+q, luego p y q. El diagnostico no etiqueta
#' estos ultimos como admisibles por el criterio estricto. Los pares se
#' combinan con la rejilla estacional restringida por ACF/PACF estacionales.
#'
#' @param identificacion Resultado de identificar_serie().
#' @param serie Serie usada para la EACF, sin media semanal deterministica cuando D=0.
#' @param serie_acf_pacf Serie separada para restringir P/Q con ACF/PACF; por defecto usa serie.
#' @param periodo Periodo estacional.
#' @param pares_eacf_override Pares (p,q) definidos manualmente; NULL aplica EACF.
#' @param max_orden_estacional Maximo P/Q permitido por el filtro estacional.
#' @param ventana_filas Filas de la ventana EACF (por defecto 4).
#' @param ventana_columnas Columnas de la ventana EACF (por defecto 6).
#' @param max_x Maximo de X dentro del triangulo EACF de la ventana (por defecto 1).
#' @param numero_pares Numero maximo de pares EACF que se conservan.
#' @param usar_criterio_respaldo Si TRUE, usa minimo numero de X cuando no hay
#'   vertices que cumplan el umbral estricto.
#' @return Lista con matriz EACF, diagnostico, pares, criterio y candidatos.
construir_candidatos_eacf <- function(identificacion, serie,
                                      periodo = stats::frequency(serie),
                                      pares_eacf_override = NULL,
                                      max_orden_estacional = 2L,
                                      ventana_filas = 4L,
                                      ventana_columnas = 6L,
                                      max_x = 1L,
                                      numero_pares = 2L,
                                      serie_acf_pacf = serie,
                                      usar_criterio_respaldo = TRUE) {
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
  ventana_filas <- validar_entero(ventana_filas, "ventana_filas", 2L)
  ventana_columnas <- validar_entero(ventana_columnas, "ventana_columnas", 2L)
  max_x <- validar_entero(max_x, "max_x", 0L)
  numero_pares <- validar_entero(numero_pares, "numero_pares", 1L)
  if (!is.logical(usar_criterio_respaldo) || length(usar_criterio_respaldo) != 1L ||
      is.na(usar_criterio_respaldo)) {
    stop("'usar_criterio_respaldo' debe ser TRUE o FALSE.", call. = FALSE)
  }
  if (ventana_filas > ventana_columnas) {
    stop("La ventana triangular requiere ventana_filas <= ventana_columnas.",
         call. = FALSE)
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
    diagnostico_ventanas <- data.frame()
    origen_pares <- "Pares (p,q) definidos manualmente por el analista tras revisar la EACF"
    criterio_seleccion <- "Override manual; no se evalua admisibilidad EACF"
    respaldo_activado <- FALSE
    minimo_x_observado <- NA_integer_
  } else {
    simbolos_originales <- identificacion$eacf_simbolos
    simbolos <- as.matrix(simbolos_originales)
    if (is.null(dim(simbolos)) || any(dim(simbolos) == 0L)) {
      stop("No se obtuvo la matriz simbolica de EACF.", call. = FALSE)
    }
    simbolos <- tolower(trimws(as.character(simbolos)))
    dim(simbolos) <- dim(simbolos_originales)
    nombres_fila <- rownames(simbolos_originales)
    nombres_col <- colnames(simbolos_originales)
    p_grid <- if (!is.null(nombres_fila)) suppressWarnings(as.integer(nombres_fila)) else
      seq_len(nrow(simbolos)) - 1L
    q_grid <- if (!is.null(nombres_col)) suppressWarnings(as.integer(nombres_col)) else
      seq_len(ncol(simbolos)) - 1L
    if (anyNA(p_grid)) p_grid <- seq_len(nrow(simbolos)) - 1L
    if (anyNA(q_grid)) q_grid <- seq_len(ncol(simbolos)) - 1L

    if (nrow(simbolos) < ventana_filas || ncol(simbolos) < ventana_columnas) {
      stop(sprintf(
        "La matriz EACF (%d x %d) no permite una ventana de %d x %d. Aumente ar_max/ma_max en identificar_serie().",
        nrow(simbolos), ncol(simbolos), ventana_filas, ventana_columnas
      ), call. = FALSE)
    }

    ventanas <- list()
    indice <- 0L
    # En la EACF, el vertice (p,q) encabeza un triangulo de valores no
    # significativos: en la primera fila se revisan las 6 columnas; en la
    # segunda, desde la segunda columna; en la tercera, desde la tercera, etc.
    # Las X situadas por debajo y a la izquierda de esa diagonal NO pertenecen
    # al triangulo candidato y no deben contarse como evidencia en contra.
    idx_triangulo <- do.call(rbind, lapply(seq_len(ventana_filas), function(h) {
      columnas <- seq.int(h, ventana_columnas)
      data.frame(fila = rep(h, length(columnas)), columna = columnas)
    }))
    n_celdas_triangulo <- nrow(idx_triangulo)

    for (i in seq_len(nrow(simbolos) - ventana_filas + 1L)) {
      for (j in seq_len(ncol(simbolos) - ventana_columnas + 1L)) {
        sub <- simbolos[i:(i + ventana_filas - 1L),
                        j:(j + ventana_columnas - 1L), drop = FALSE]
        # Se conserva tambien el conteo rectangular para auditar la diferencia.
        # Una celda desconocida se trata conservadoramente como X.
        reconocidas_rect <- sub %in% c("o", "0", "x")
        n_x_rectangular <- sum(sub == "x", na.rm = TRUE) +
          sum(!reconocidas_rect)
        simbolos_triangulo <- sub[
          cbind(idx_triangulo$fila, idx_triangulo$columna)
        ]
        reconocidas_tri <- simbolos_triangulo %in% c("o", "0", "x")
        n_x <- sum(simbolos_triangulo == "x", na.rm = TRUE) +
          sum(!reconocidas_tri)
        indice <- indice + 1L
        ventanas[[indice]] <- data.frame(
          p = p_grid[i], q = q_grid[j],
          n_x = as.integer(n_x),
          n_celdas = as.integer(n_celdas_triangulo),
          n_x_rectangular = as.integer(n_x_rectangular),
          n_celdas_rectangulares = as.integer(ventana_filas * ventana_columnas),
          filas_inicio = p_grid[i], columnas_inicio = q_grid[j],
          admisible = n_x <= max_x,
          stringsAsFactors = FALSE
        )
      }
    }
    diagnostico_ventanas <- do.call(rbind, ventanas)
    admisibles <- diagnostico_ventanas[diagnostico_ventanas$admisible, , drop = FALSE]
    admisibles <- admisibles[order(admisibles$p, admisibles$q), , drop = FALSE]
    admisibles <- admisibles[!duplicated(admisibles[, c("p", "q")]), , drop = FALSE]
    respaldo_activado <- FALSE
    minimo_x_observado <- as.integer(min(diagnostico_ventanas$n_x, na.rm = TRUE))

    if (nrow(admisibles)) {
      seleccion <- utils::head(admisibles, numero_pares)
      criterio_seleccion <- paste0(
        "EACF estricto: vertices con <= ", max_x,
        " X en el triangulo; ordenados por p y q"
      )
    } else {
      if (!isTRUE(usar_criterio_respaldo)) {
        mejor <- diagnostico_ventanas[order(diagnostico_ventanas$n_x,
                                             diagnostico_ventanas$p + diagnostico_ventanas$q,
                                             diagnostico_ventanas$p,
                                             diagnostico_ventanas$q), , drop = FALSE]
        stop(paste0(
          "La EACF no presenta vertices con <= ", max_x,
          " X y el criterio de respaldo esta desactivado. Mejor vertice: p=",
          mejor$p[1], ", q=", mejor$q[1], ", X en triangulo=", mejor$n_x[1], "."
        ), call. = FALSE)
      }
      respaldo_activado <- TRUE
      minimo_x_observado <- as.integer(min(diagnostico_ventanas$n_x, na.rm = TRUE))
      respaldo <- diagnostico_ventanas[
        diagnostico_ventanas$n_x == minimo_x_observado, , drop = FALSE
      ]
      # Regla de respaldo determinista y parsimoniosa: menor numero de X;
      # los empates se resuelven por menor p+q, luego p y finalmente q.
      respaldo <- respaldo[order(respaldo$p + respaldo$q,
                                 respaldo$p, respaldo$q), , drop = FALSE]
      seleccion <- utils::head(respaldo, numero_pares)
      criterio_seleccion <- paste0(
        "Respaldo automatico: no hubo vertices con <= ", max_x,
        " X; se eligieron hasta ", numero_pares,
        " vertices con el minimo observado (", minimo_x_observado,
        " X triangulares), desempate por p+q, p y q"
      )
    }

    pares <- unique(seleccion[, c("p", "q"), drop = FALSE])
    rownames(pares) <- NULL
    diagnostico_ventanas$seleccionado <- FALSE
    claves_seleccion <- paste(seleccion$p, seleccion$q, sep = "_")
    claves_ventanas <- paste(diagnostico_ventanas$p,
                             diagnostico_ventanas$q, sep = "_")
    diagnostico_ventanas$seleccionado <- claves_ventanas %in% claves_seleccion
    diagnostico_ventanas$criterio_seleccion <- ifelse(
      diagnostico_ventanas$seleccionado,
      if (respaldo_activado) "Respaldo automatico: minimo X triangular" else
        "EACF estricto: maximo una X triangular",
      ifelse(diagnostico_ventanas$admisible,
             "Admisible EACF estricto, no seleccionado por limite de pares",
             "No seleccionado")
    )
    origen_pares <- criterio_seleccion
  }

  serie_acf_pacf <- stats::ts(as.numeric(serie_acf_pacf),
                              frequency = periodo)
  max_lag <- min(4L * periodo, length(serie_acf_pacf) - 1L)
  rezagos_estacionales <- periodo * seq_len(max(0L, floor(max_lag / periodo)))
  tabla_estacional <- if (length(rezagos_estacionales)) {
    resumen_acf_pacf(serie_acf_pacf, rezagos_estacionales)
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
  rejilla_estacional <- expand.grid(P = P_vals, Q = Q_vals)
  candidatos <- merge(pares, rejilla_estacional, by = NULL, sort = FALSE)
  candidatos <- unique(candidatos[, c("p", "q", "P", "Q"), drop = FALSE])
  candidatos <- candidatos[order(candidatos$p + candidatos$q +
                                    candidatos$P + candidatos$Q,
                                  candidatos$p, candidatos$q,
                                  candidatos$P, candidatos$Q), , drop = FALSE]
  rownames(candidatos) <- NULL

  list(
    pares_eacf = pares,
    origen_pares = origen_pares,
    diagnostico_ventanas = diagnostico_ventanas,
    diagnostico_triangulos = diagnostico_ventanas,
    tabla_estacional = tabla_estacional,
    rejilla_estacional = rejilla_estacional,
    P_max = P_max,
    Q_max = Q_max,
    P_vals = P_vals,
    Q_vals = Q_vals,
    candidatos = candidatos,
    numero_candidatos = nrow(candidatos),
    ventana_filas = ventana_filas,
    ventana_columnas = ventana_columnas,
    max_x = max_x,
    numero_pares = numero_pares,
    criterio_seleccion = criterio_seleccion,
    respaldo_activado = respaldo_activado,
    minimo_x_observado = minimo_x_observado,
    usar_criterio_respaldo = usar_criterio_respaldo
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
