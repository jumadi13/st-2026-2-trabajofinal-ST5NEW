# -----------------------------------------------------------------------------
# funciones_validacion.R
# Validación predictiva: origen móvil, cobertura, Diebold-Mariano y sensibilidad.
# -----------------------------------------------------------------------------

#' Construir el calendario de origenes moviles para la validacion validación predictiva
#'
#' Se forman tres bloques de origenes diarios consecutivos: uno prepandemia en
#' noviembre de 2019, otro alrededor de la intervencion del 21/03/2020 y otro al
#' final de la muestra. Cada bloque tiene al menos 25 origenes. Las pruebas DM
#' se calculan por bloque, sin concatenar periodos temporalmente separados.
#'
#' @param fechas Fechas diarias ordenadas.
#' @param fecha_intervencion Fecha conocida de intervención.
#' @param horizonte Maximo horizonte de pronostico.
#' @param n_por_bloque Numero de origenes consecutivos por bloque.
#' @param minimo_entrenamiento Minimo de observaciones de entrenamiento.
#' @return Data frame con indices y fechas de origen y bloque.
crear_origenes_validacion <- function(fechas,
                                 fecha_intervencion,
                                 horizonte = 14L,
                                 n_por_bloque = 25L,
                                 minimo_entrenamiento = 730L) {
  fechas <- as.Date(fechas)
  fecha_intervencion <- as.Date(fecha_intervencion)
  n <- length(fechas)
  horizonte <- as.integer(horizonte)
  n_por_bloque <- as.integer(n_por_bloque)
  minimo_entrenamiento <- as.integer(minimo_entrenamiento)

  if (n < 1L || anyNA(fechas) || is.unsorted(fechas, strictly = TRUE) ||
      (n > 1L && any(diff(fechas) != 1))) {
    stop("'fechas' debe contener un calendario diario completo, ordenado y sin duplicados.",
         call. = FALSE)
  }
  if (length(horizonte) != 1L || is.na(horizonte) || horizonte < 1L ||
      length(n_por_bloque) != 1L || is.na(n_por_bloque) || n_por_bloque < 25L) {
    stop("Se requiere horizonte positivo y al menos 25 origenes por bloque.",
         call. = FALSE)
  }
  idx_evento <- match(fecha_intervencion, fechas)
  if (is.na(idx_evento)) {
    stop("La fecha de intervencion no aparece en el calendario.", call. = FALSE)
  }

  # Bloque prepandemia: fechas consecutivas en noviembre de 2019. Al retirar
  # los objetivos de 2020, este bloque ofrece un referente anterior al quiebre.
  idx_pre2020 <- match(as.Date("2019-11-01"), fechas)
  if (is.na(idx_pre2020)) {
    stop("La fecha inicial del bloque prepandemia (01/11/2019) no aparece en el calendario.",
         call. = FALSE)
  }
  origenes_2019 <- idx_pre2020 + seq_len(n_por_bloque) - 1L

  # Bloque 2020: origenes consecutivos alrededor del comienzo de la intervencion.
  inicio_2020 <- idx_evento - floor(n_por_bloque / 2)
  origenes_2020 <- inicio_2020 + seq_len(n_por_bloque) - 1L

  # Bloque reciente: los ultimos origenes que permiten observar todo el horizonte.
  fin_origen_reciente <- n - horizonte
  inicio_reciente <- fin_origen_reciente - n_por_bloque + 1L
  origenes_2021 <- seq.int(inicio_reciente, fin_origen_reciente)

  origenes <- c(origenes_2019, origenes_2020, origenes_2021)
  bloques <- c(rep("Prepandemia 2019", length(origenes_2019)),
               rep("Intervencion 2020", length(origenes_2020)),
               rep("Regimen reciente 2021", length(origenes_2021)))
  if (any(origenes <= minimo_entrenamiento) || any(origenes + horizonte > n)) {
    stop("La muestra no permite construir los tres bloques con el entrenamiento y horizonte solicitados.",
         call. = FALSE)
  }
  if (anyDuplicated(origenes)) {
    stop("Los bloques de validacion producen origenes duplicados.", call. = FALSE)
  }

  data.frame(
    id_origen = seq_along(origenes),
    indice_origen = as.integer(origenes),
    fecha_origen = fechas[origenes],
    bloque = bloques,
    stringsAsFactors = FALSE
  )
}

#' Extraer una columna de un objeto forecast para un nivel nominal
extraer_nivel_forecast <- function(matriz, nivel, n) {
  if (is.null(matriz)) return(rep(NA_real_, n))
  matriz <- as.matrix(matriz)
  if (nrow(matriz) != n) {
    stop("La matriz de intervalos no tiene el horizonte esperado.", call. = FALSE)
  }
  etiquetas <- colnames(matriz)
  objetivo <- paste0(nivel, "%")
  j <- if (!is.null(etiquetas)) match(objetivo, etiquetas) else NA_integer_
  if (is.na(j) && !is.null(etiquetas)) {
    numeros <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", etiquetas)))
    candidatos <- which(is.finite(numeros))
    if (length(candidatos)) j <- candidatos[which.min(abs(numeros[candidatos] - nivel))]
  }
  if (is.na(j)) {
    if (ncol(matriz) == 1L && nivel == 80) j <- 1L
    else stop("No se encontro el intervalo nominal de ", nivel, "%.", call. = FALSE)
  }
  as.numeric(matriz[, j])
}

#' Revertir una distribucion de pronostico Box-Cox a la escala original
revertir_forecast_boxcox <- function(fc, lambda, horizonte) {
  media_bc <- as.numeric(fc$mean)
  se <- if (!is.null(fc$se)) as.numeric(fc$se) else rep(NA_real_, horizonte)
  if (length(media_bc) != horizonte) {
    stop("El pronostico no devolvio el horizonte solicitado.", call. = FALSE)
  }
  varianza <- if (all(is.finite(se))) se^2 else NULL
  media <- tryCatch(
    forecast::InvBoxCox(media_bc, lambda = lambda, biasadj = TRUE, fvar = varianza),
    error = function(e) forecast::InvBoxCox(media_bc, lambda = lambda)
  )
  lower80_bc <- extraer_nivel_forecast(fc$lower, 80, horizonte)
  upper80_bc <- extraer_nivel_forecast(fc$upper, 80, horizonte)
  lower95_bc <- extraer_nivel_forecast(fc$lower, 95, horizonte)
  upper95_bc <- extraer_nivel_forecast(fc$upper, 95, horizonte)

  # Para conteos positivos, el limite inferior se restringe a cero. Si una
  # transformacion con lambda positivo cruza su frontera algebraica, el limite
  # se toma como cero y queda identificado en el registro de validacion.
  inv_intervalo <- function(x) {
    if (abs(lambda) < 1e-8) return(exp(x))
    frontera <- -1 / lambda
    x_ok <- if (lambda > 0) {
      pmax(x, frontera + 1e-8)
    } else {
      pmin(x, frontera - 1e-8)
    }
    forecast::InvBoxCox(x_ok, lambda = lambda)
  }
  list(
    media = pmax(0, as.numeric(media)),
    lower80 = pmax(0, as.numeric(inv_intervalo(lower80_bc))),
    upper80 = pmax(0, as.numeric(inv_intervalo(upper80_bc))),
    lower95 = pmax(0, as.numeric(inv_intervalo(lower95_bc))),
    upper95 = pmax(0, as.numeric(inv_intervalo(upper95_bc)))
  )
}

#' Construir los regresores deterministas base en un origen movil
#'
#' Las columnas base (constante o deriva) se fijan como parte de la especificación.
#' La respuesta a la intervencion conocida, en cambio, se vuelve a seleccionar
#' y estimar usando solo la informacion disponible en el origen.
crear_xreg_base_validacion <- function(resultado, indices_train, indices_future) {
  xreg_base <- resultado$intervencion$xreg_base
  if (is.null(xreg_base)) return(list(train = NULL, future = NULL))
  xreg_base <- as.matrix(xreg_base)
  list(
    train = xreg_base[indices_train, , drop = FALSE],
    future = xreg_base[indices_future, , drop = FALSE]
  )
}

#' Ajustar y pronosticar un SARIMA fijo en un origen movil
#'
#' Box-Cox, la respuesta a una intervencion ya ocurrida y los atipicos se
#' estiman de nuevo con el entrenamiento del origen. El orden SARIMA elegido
#' en etapa de especificación se mantiene fijo como protocolo declarado; sus parametros se
#' reestiman por ML en cada origen.
pronosticar_sarima_origen <- function(resultado, conteos, fechas, indices_train,
                                      indices_future, fecha_intervencion,
                                      umbral_atipicos = 3.5,
                                      maxit_iloop = 4L,
                                      maxit_oloop = 4L) {
  s <- as.integer(resultado$frecuencia)
  fechas_train <- fechas[indices_train]
  fechas_future <- fechas[indices_future]
  fecha_origen <- max(fechas_train)
  train_y <- as.numeric(conteos[indices_train])
  if (any(!is.finite(train_y)) || any(train_y <= 0)) {
    stop("La serie de entrenamiento debe ser positiva y finita para Box-Cox.",
         call. = FALSE)
  }

  # lambda se calcula exclusivamente con el entrenamiento disponible en t.
  perfil <- perfil_lambda(
    serie = stats::ts(train_y, frequency = s),
    fechas = fechas_train,
    fecha_intervencion = fecha_intervencion,
    periodo = s,
    p_aux = 4L,
    p_sens = 4L,
    lambda_limites = c(-1, 2),
    paso_lambda = 0.10
  )
  lambda_train <- perfil$lambda_usado
  train_bc <- stats::ts(forecast::BoxCox(train_y, lambda = lambda_train),
                        frequency = s)

  orden <- as.integer(forecast::arimaorder(resultado$modelo_seleccionado_sin_atipicos))
  if (length(orden) < 6L) stop("No se pudo recuperar el orden SARIMA seleccionado.")
  orden_regular <- orden[c(1, 2, 3)]
  orden_estacional <- orden[c(4, 5, 6)]
  orden_completo <- c(orden_regular, orden_estacional)

  base <- crear_xreg_base_validacion(resultado, indices_train, indices_future)
  xreg_train <- base$train
  xreg_future <- base$future
  tipo_intervencion <- "No conocida en el origen"
  delta_intervencion <- NA_real_

  # El evento solo puede entrar como regresor a partir de una fecha de origen
  # en la que ya se haya observado. Su forma y parametros se estiman de nuevo
  # sobre el entrenamiento, no con los resultados de la muestra completa.
  if (fecha_origen >= as.Date(fecha_intervencion)) {
    intervencion_origen <- ajustar_intervencion(
      serie = train_bc,
      fechas = fechas_train,
      fecha_intervencion = fecha_intervencion,
      orden_base = orden_completo,
      seleccion_manual = resultado$decisiones$intervencion,
      xreg_base = base$train
    )
    tipo_intervencion <- intervencion_origen$tipo_elegido
    delta_intervencion <- intervencion_origen$delta
    xreg_train <- intervencion_origen$xreg

    columna_evento <- switch(
      tipo_intervencion,
      "Abrupta permanente" = "abrupta_permanente",
      "Abrupta temporal" = "abrupta_temporal",
      "Gradual permanente" = "gradual_permanente",
      "Gradual temporal" = "gradual_temporal",
      NULL
    )
    if (!is.null(columna_evento)) {
      delta_forma <- if (is.finite(delta_intervencion)) delta_intervencion else 0.7
      formas_futuras <- crear_xreg_intervencion(
        fechas_future, fecha_intervencion, delta = delta_forma
      )
      evento_future <- matrix(
        formas_futuras[, columna_evento], ncol = 1L,
        dimnames = list(NULL, "intervencion")
      )
      xreg_future <- combinar_xreg(base$future, evento_future)
    } else {
      xreg_future <- base$future
    }
  }

  # Chen-Liu se ejecuta dentro de cada origen, únicamente sobre el pasado.
  # El orden SARIMA no se vuelve a seleccionar durante las iteraciones.
  ajuste_tso <- tryCatch({
    xreg_tso <- if (is.null(xreg_train)) NULL else
      stats::ts(xreg_train, start = stats::start(train_bc), frequency = s)
    ajustar_tso_rango_completo(
      y = train_bc,
      xreg = xreg_tso,
      cval = umbral_atipicos,
      delta = resultado$decisiones$delta_TC,
      types = c("AO", "IO", "LS", "TC"),
      maxit = resultado$decisiones$maxit_atipicos,
      maxit.iloop = maxit_iloop,
      maxit.oloop = maxit_oloop,
      args.tsmethod = list(
        order = orden_regular,
        seasonal = list(order = orden_estacional, period = s),
        method = "ML",
        include.mean = FALSE,
        optim.control = list(maxit = 1000L, reltol = 1e-8)
      )
    )
  }, error = function(e) e)

  if (inherits(ajuste_tso, "error")) {
    train_ajustada <- as.numeric(train_bc)
    n_atipicos <- NA_integer_
    estado_atipicos <- paste0(
      "TSO no convergio en este origen; se ajusto sin correccion: ",
      conditionMessage(ajuste_tso)
    )
  } else {
    train_ajustada <- if (is.null(ajuste_tso$yadj)) {
      as.numeric(train_bc)
    } else as.numeric(ajuste_tso$yadj)
    if (length(train_ajustada) != length(train_bc) ||
        any(!is.finite(train_ajustada))) {
      stop("Chen-Liu devolvio una serie ajustada invalida en el origen ",
           as.character(fecha_origen), ".", call. = FALSE)
    }
    n_atipicos <- if (is.null(ajuste_tso$outliers)) 0L else NROW(ajuste_tso$outliers)
    estado_atipicos <- "Chen-Liu estimado solo con el entrenamiento"
  }

  train_ajustada_ts <- stats::ts(train_ajustada, frequency = s)
  ajuste <- forecast::Arima(
    train_ajustada_ts,
    order = orden_regular,
    seasonal = list(order = orden_estacional, period = s),
    xreg = xreg_train,
    method = "ML",
    include.mean = FALSE,
    include.drift = FALSE,
    include.constant = FALSE
  )
  fc <- if (is.null(xreg_future)) {
    forecast::forecast(ajuste, h = length(indices_future), level = c(80, 95))
  } else {
    forecast::forecast(ajuste, h = length(indices_future),
                       xreg = xreg_future, level = c(80, 95))
  }
  inv <- revertir_forecast_boxcox(fc, lambda_train, length(indices_future))
  list(
    pronostico = inv,
    lambda = lambda_train,
    n_atipicos = n_atipicos,
    estado_atipicos = estado_atipicos,
    tipo_intervencion = tipo_intervencion,
    delta_intervencion = delta_intervencion,
    sigma = sqrt(ajuste$sigma2)
  )
}

#' Pronosticar ETS y naive estacional en un origen movil
pronosticar_referentes_origen <- function(conteos_train, lambda_train, horizonte,
                                          periodo = 7L) {
  y <- as.numeric(conteos_train)
  y_bc <- forecast::BoxCox(y, lambda = lambda_train)
  y_bc_ts <- stats::ts(y_bc, frequency = periodo)
  ets_fit <- forecast::ets(y_bc_ts, model = "ZZZ")
  ets_fc <- forecast::forecast(ets_fit, h = horizonte, level = c(80, 95))
  ets_inv <- revertir_forecast_boxcox(ets_fc, lambda_train, horizonte)

  naive_fit <- stats::ts(y, frequency = periodo)
  naive_fc <- forecast::snaive(naive_fit, h = horizonte, level = c(80, 95))
  naive_inv <- list(
    media = pmax(0, as.numeric(naive_fc$mean)),
    lower80 = pmax(0, extraer_nivel_forecast(naive_fc$lower, 80, horizonte)),
    upper80 = pmax(0, extraer_nivel_forecast(naive_fc$upper, 80, horizonte)),
    lower95 = pmax(0, extraer_nivel_forecast(naive_fc$lower, 95, horizonte)),
    upper95 = pmax(0, extraer_nivel_forecast(naive_fc$upper, 95, horizonte))
  )
  list(ETS = ets_inv, `Naive estacional` = naive_inv)
}

#' Calcular un origen de validacion (funcion worker, tambien usada en serie)
procesar_origen_validacion <- function(i, ctx) {
  resultado <- ctx$resultado
  conteos <- ctx$conteos
  fechas <- ctx$fechas
  origenes <- ctx$origenes
  horizonte <- ctx$horizonte
  ventana <- ctx$ventana
  longitud_ventana <- ctx$longitud_ventana
  modelos <- ctx$modelos
  fecha_intervencion <- ctx$fecha_intervencion
  umbral_atipicos <- ctx$umbral_atipicos
  checkpoint_dir <- ctx$checkpoint_dir
  firma <- ctx$firma

  idx_origen <- origenes$indice_origen[i]
  inicio <- if (ventana == "expansiva") 1L else
    max(1L, idx_origen - as.integer(longitud_ventana) + 1L)
  indices_train <- seq.int(inicio, idx_origen)
  indices_future <- seq.int(idx_origen + 1L, idx_origen + horizonte)
  y_train <- as.numeric(conteos[indices_train])
  periodo <- as.integer(resultado$frecuencia)
  if (!is.finite(periodo) || periodo < 1L || length(y_train) <= periodo) {
    stop("El entrenamiento no contiene suficientes datos para calcular el escalador MASE estacional.",
         call. = FALSE)
  }
  escala_mase <- mean(abs(y_train[(periodo + 1L):length(y_train)] -
                            y_train[seq_len(length(y_train) - periodo)]))
  if (!is.finite(escala_mase) || escala_mase <= 0) {
    stop("El escalador MASE no es positivo en el origen ",
         as.character(fechas[idx_origen]), ".", call. = FALSE)
  }

  sarima <- NULL
  if ("SARIMA" %in% modelos) {
    sarima <- pronosticar_sarima_origen(
      resultado, conteos, fechas, indices_train, indices_future,
      fecha_intervencion = fecha_intervencion,
      umbral_atipicos = umbral_atipicos,
      maxit_iloop = resultado$decisiones$maxit_iloop,
      maxit_oloop = resultado$decisiones$maxit_oloop
    )
  }
  lambda_para_referentes <- if (!is.null(sarima)) sarima$lambda else {
    perfil <- perfil_lambda(
      stats::ts(y_train, frequency = resultado$frecuencia),
      fechas[indices_train], fecha_intervencion,
      periodo = resultado$frecuencia, p_aux = 4L, p_sens = 4L,
      lambda_limites = c(-1, 2), paso_lambda = 0.10
    )
    perfil$lambda_usado
  }
  referentes <- if (any(c("ETS", "Naive estacional") %in% modelos)) {
    pronosticar_referentes_origen(y_train, lambda_para_referentes,
                                  horizonte, periodo = resultado$frecuencia)
  } else list()

  pronosticos_i <- list()
  if (!is.null(sarima)) pronosticos_i[["SARIMA"]] <- sarima$pronostico
  for (m in intersect(names(referentes), modelos)) {
    pronosticos_i[[m]] <- referentes[[m]]
  }
  piezas <- lapply(names(pronosticos_i), function(m) {
    pr <- pronosticos_i[[m]]
    observado <- as.numeric(conteos[indices_future])
    error <- observado - pr$media
    data.frame(
      id_origen = origenes$id_origen[i],
      bloque = origenes$bloque[i],
      fecha_origen = fechas[idx_origen],
      fecha_objetivo = fechas[indices_future],
      horizonte = seq_len(horizonte),
      ventana = ventana,
      modelo = m,
      lambda_entrenamiento = if (m == "SARIMA" && !is.null(sarima)) sarima$lambda else lambda_para_referentes,
      n_atipicos_entrenamiento = if (m == "SARIMA" && !is.null(sarima)) sarima$n_atipicos else NA_integer_,
      estado_deteccion = if (m == "SARIMA" && !is.null(sarima)) sarima$estado_atipicos else "No aplica al referente",
      intervencion_entrenamiento = if (m == "SARIMA" && !is.null(sarima)) sarima$tipo_intervencion else "No aplica",
      delta_intervencion_entrenamiento = if (m == "SARIMA" && !is.null(sarima)) sarima$delta_intervencion else NA_real_,
      observado = observado,
      pronostico = as.numeric(pr$media),
      lower80 = as.numeric(pr$lower80), upper80 = as.numeric(pr$upper80),
      lower95 = as.numeric(pr$lower95), upper95 = as.numeric(pr$upper95),
      error = error,
      error_absoluto = abs(error),
      MASE_origen = abs(error) / escala_mase,
      escalador_MASE = escala_mase,
      stringsAsFactors = FALSE
    )
  })
  pronosticos_i <- do.call(rbind, piezas)

  # Cada worker escribe un archivo distinto. La escritura temporal + rename
  # conserva la semantica atomica del checkpoint en Windows.
  if (!is.null(checkpoint_dir)) {
    archivo_checkpoint <- file.path(checkpoint_dir, sprintf("origen_%03d.rds", i))
    temporal <- tempfile(pattern = sprintf("origen_%03d_", i),
                         tmpdir = checkpoint_dir, fileext = ".rds")
    saveRDS(list(firma = firma, ventana = ventana,
                 id_origen = origenes$id_origen[i],
                 pronosticos = pronosticos_i),
            temporal, version = 3)
    if (!file.rename(temporal, archivo_checkpoint)) {
      unlink(temporal)
      stop("No se pudo confirmar el checkpoint del origen ", i,
           " (", ventana, ").", call. = FALSE)
    }
  }
  list(indice = i, pronosticos = pronosticos_i)
}

#' Adaptador para PSOCK: el contexto grande se exporta una sola vez por worker.
procesar_origen_validacion_worker <- function(i) {
  procesar_origen_validacion(i, .ctx_validacion_worker)
}

#' Ejecutar el backtest en varios origenes y con una ventana dada
backtest_origen_movil <- function(resultado, conteos, fechas, origenes, horizonte,
                           ventana = c("expansiva", "deslizante"),
                           longitud_ventana = 730L,
                           modelos = c("SARIMA", "ETS", "Naive estacional"),
                           fecha_intervencion = as.Date("2020-03-21"),
                           umbral_atipicos = 3.5,
                           checkpoint_dir = NULL,
                           firma = NULL,
                           n_workers = 2L) {
  ventana <- match.arg(ventana)
  n_workers <- as.integer(n_workers)
  if (length(n_workers) != 1L || is.na(n_workers) || n_workers < 1L) {
    stop("n_workers debe ser un entero positivo.", call. = FALSE)
  }
  if (!is.null(checkpoint_dir)) {
    dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
  }

  ctx <- list(
    resultado = resultado, conteos = conteos, fechas = fechas,
    origenes = origenes, horizonte = horizonte, ventana = ventana,
    longitud_ventana = longitud_ventana, modelos = modelos,
    fecha_intervencion = fecha_intervencion,
    umbral_atipicos = umbral_atipicos,
    checkpoint_dir = checkpoint_dir, firma = firma
  )
  salida <- vector("list", nrow(origenes))
  pendientes <- integer()

  # Recuperar primero en el proceso principal; solo se distribuyen los faltantes.
  for (i in seq_len(nrow(origenes))) {
    archivo_checkpoint <- if (is.null(checkpoint_dir)) NULL else
      file.path(checkpoint_dir, sprintf("origen_%03d.rds", i))
    guardado <- if (!is.null(archivo_checkpoint) && file.exists(archivo_checkpoint))
      tryCatch(readRDS(archivo_checkpoint), error = function(e) NULL) else NULL
    if (is.list(guardado) && identical(guardado$firma, firma) &&
        identical(guardado$ventana, ventana) &&
        identical(guardado$id_origen, origenes$id_origen[i]) &&
        is.data.frame(guardado$pronosticos)) {
      salida[[i]] <- guardado$pronosticos
    } else {
      pendientes <- c(pendientes, i)
    }
  }

  if (length(pendientes)) {
    n_workers_real <- min(n_workers, length(pendientes))
    if (n_workers_real == 1L) {
      message("Validacion ", ventana, ": ejecucion secuencial de ",
              length(pendientes), " origenes pendientes.")
      for (i in pendientes) {
        res <- procesar_origen_validacion(i, ctx)
        salida[[i]] <- res$pronosticos
        if (i %% 5L == 0L || i == nrow(origenes)) {
          message("Validacion ", ventana, ": origen ", i, " de ",
                  nrow(origenes), " (", as.character(fechas[origenes$indice_origen[i]]), ").")
        }
      }
    } else {
      message("Validacion ", ventana, ": ", length(pendientes),
              " origenes pendientes en paralelo con ", n_workers_real,
              " workers PSOCK.")
      cl <- parallel::makeCluster(n_workers_real, type = "PSOCK", outfile = "")
      on.exit(parallel::stopCluster(cl), add = TRUE)
      # Limitar BLAS/OpenMP a un hilo por proceso para evitar sobresuscripcion.
      parallel::clusterCall(cl, function() {
        Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
                   MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
        NULL
      })
      # Exportar las funciones auxiliares definidas por el proyecto. Las
      # funciones de paquetes se invocan con namespace explicito en el codigo.
      nombres_funciones <- ls(envir = .GlobalEnv, all.names = TRUE)
      nombres_funciones <- nombres_funciones[vapply(
        nombres_funciones,
        function(nm) is.function(get(nm, envir = .GlobalEnv, inherits = FALSE)),
        logical(1)
      )]
      parallel::clusterExport(cl, nombres_funciones, envir = .GlobalEnv)
      .ctx_validacion_worker <- ctx
      parallel::clusterExport(cl, ".ctx_validacion_worker", envir = environment())
      resultados <- parallel::parLapplyLB(
        cl, pendientes, procesar_origen_validacion_worker
      )
      for (res in resultados) salida[[res$indice]] <- res$pronosticos
      for (i in pendientes) {
        if (i %% 5L == 0L || i == nrow(origenes)) {
          message("Validacion ", ventana, ": origen ", i, " de ",
                  nrow(origenes), " (", as.character(fechas[origenes$indice_origen[i]]), ") guardado.")
        }
      }
      rm(.ctx_validacion_worker)
    }
  }
  do.call(rbind, salida)
}

#' Resumir MASE y RMSE por modelo y horizonte
metricas_por_horizonte <- function(pronosticos, muestra = "Completa") {
  if (is.null(pronosticos) || !nrow(pronosticos)) return(data.frame())
  grupos <- split(pronosticos, interaction(pronosticos$modelo,
                                           pronosticos$horizonte, drop = TRUE))
  salida <- lapply(grupos, function(d) {
    data.frame(
      muestra = muestra,
      modelo = d$modelo[1],
      horizonte = d$horizonte[1],
      n_origenes = nrow(d),
      MASE = mean(d$MASE_origen, na.rm = TRUE),
      RMSE = sqrt(mean(d$error^2, na.rm = TRUE)),
      MAE = mean(d$error_absoluto, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  tabla <- do.call(rbind, salida)
  tabla <- tabla[order(tabla$modelo, tabla$horizonte), , drop = FALSE]
  rownames(tabla) <- NULL
  tabla
}

#' Cobertura empirica de los intervalos de pronostico
cobertura_por_horizonte <- function(pronosticos, tolerancia = 0.05) {
  grupos <- split(pronosticos, interaction(pronosticos$modelo,
                                           pronosticos$horizonte, drop = TRUE))
  salida <- lapply(grupos, function(d) {
    c80 <- mean(d$observado >= d$lower80 & d$observado <= d$upper80,
                na.rm = TRUE)
    c95 <- mean(d$observado >= d$lower95 & d$observado <= d$upper95,
                na.rm = TRUE)
    data.frame(
      modelo = d$modelo[1], horizonte = d$horizonte[1],
      n_origenes = nrow(d),
      n_validos80 = sum(is.finite(d$lower80) & is.finite(d$upper80) & is.finite(d$observado)),
      n_validos95 = sum(is.finite(d$lower95) & is.finite(d$upper95) & is.finite(d$observado)),
      cobertura80 = c80, cobertura95 = c95,
      brecha80 = c80 - 0.80, brecha95 = c95 - 0.95,
      ancho80 = mean(d$upper80 - d$lower80, na.rm = TRUE),
      ancho95 = mean(d$upper95 - d$lower95, na.rm = TRUE),
      tolerancia = tolerancia,
      cumple80 = is.finite(c80) && abs(c80 - 0.80) <= tolerancia,
      cumple95 = is.finite(c95) && abs(c95 - 0.95) <= tolerancia,
      stringsAsFactors = FALSE
    )
  })
  tabla <- do.call(rbind, salida)
  tabla$cumple_ambas <- tabla$cumple80 & tabla$cumple95
  tabla <- tabla[order(tabla$modelo, tabla$horizonte), , drop = FALSE]
  rownames(tabla) <- NULL
  tabla
}

#' Diebold-Mariano con correccion HLN y covarianzas separadas por bloque
#'
#' La perdida es el error cuadratico por origen (power = 2, como en el
#' ejemplo de la guía). Se usa HAC de Bartlett hasta h-1 rezagos y la
#' correccion de Harvey-Leybourne-Newbold para muestras finitas. El vector
#' 'bloque' impide construir covarianzas entre periodos separados.
calcular_dm_hln <- function(perdida_1, perdida_2, horizonte, bloque = NULL) {
  d <- as.numeric(perdida_1) - as.numeric(perdida_2)
  ok <- is.finite(d)
  d <- d[ok]
  if (!is.null(bloque)) bloque <- as.character(bloque[ok])
  n <- length(d)
  h <- as.integer(horizonte)
  vacio <- list(n = n, diferencia_media = if (n) mean(d) else NA_real_,
                DM = NA_real_, DM_HLN = NA_real_, p_valor = NA_real_,
                grados_libertad = max(0L, n - 1L))
  if (n <= h + 2L || h < 1L) return(vacio)
  media <- mean(d)
  u <- d - media
  gamma0 <- sum(u^2) / n
  var_largo_plazo <- gamma0
  if (h > 1L) {
    for (k in seq_len(min(h - 1L, n - 1L))) {
      i <- seq_len(n - k)
      if (!is.null(bloque)) i <- i[bloque[i] == bloque[i + k]]
      if (length(i)) {
        gamma_k <- sum(u[i] * u[i + k]) / n
        var_largo_plazo <- var_largo_plazo + 2 * (1 - k / h) * gamma_k
      }
    }
  }
  if (!is.finite(var_largo_plazo) || var_largo_plazo <= 0) return(vacio)
  dm <- media / sqrt(var_largo_plazo / n)
  factor_hln <- sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n)
  if (!is.finite(factor_hln) || factor_hln <= 0) return(vacio)
  dm_hln <- dm * factor_hln
  p <- 2 * stats::pt(abs(dm_hln), df = n - 1L, lower.tail = FALSE)
  list(n = n, diferencia_media = media, DM = dm, DM_HLN = dm_hln,
       p_valor = p, grados_libertad = n - 1L,
       varianza_largo_plazo = var_largo_plazo,
       factor_HLN = factor_hln)
}

#' Comparar pares de modelos mediante DM-HLN por horizonte y bloque
#'
#' La corrección HLN se aplica a cada bloque de orígenes consecutivos por
#' separado. No se concatenan como si fueran contiguas las observaciones del
#' los bloques prepandemia, de intervención y reciente.
comparar_dm_origenes <- function(pronosticos, muestra = "Completa") {
  pares <- list(c("SARIMA", "ETS"),
                c("SARIMA", "Naive estacional"),
                c("ETS", "Naive estacional"))
  salida <- list()
  contador <- 0L
  bloques <- unique(as.character(pronosticos$bloque))
  for (bloque_i in bloques) {
    datos_bloque <- pronosticos[pronosticos$bloque == bloque_i, , drop = FALSE]
    for (h in sort(unique(datos_bloque$horizonte))) {
      for (par in pares) {
        a <- datos_bloque[datos_bloque$modelo == par[1] &
                            datos_bloque$horizonte == h, , drop = FALSE]
        b <- datos_bloque[datos_bloque$modelo == par[2] &
                            datos_bloque$horizonte == h, , drop = FALSE]
        if (!nrow(a) || !nrow(b)) next
        clave <- c("id_origen", "bloque", "fecha_origen", "fecha_objetivo")
        emparejado <- merge(a[, c(clave, "error")],
                            b[, c(clave, "error")],
                            by = clave, suffixes = c("_1", "_2"))
        if (!nrow(emparejado)) next
        # Se sigue la especificacion de perdida cuadratica del ejemplo de la
        # guia (dm.test con power = 2). MASE se conserva para la curva principal.
        dm <- calcular_dm_hln(
          emparejado$error_1^2, emparejado$error_2^2,
          horizonte = h
        )
        contador <- contador + 1L
        salida[[contador]] <- data.frame(
          muestra = muestra, bloque = bloque_i, horizonte = h,
          modelo_1 = par[1], modelo_2 = par[2],
          n = dm$n, diferencia_perdida = dm$diferencia_media,
          DM = dm$DM, DM_HLN = dm$DM_HLN,
          grados_libertad = dm$grados_libertad,
          p_valor = dm$p_valor,
          ganador_observado = if (!is.finite(dm$diferencia_media)) NA_character_ else
            if (dm$diferencia_media < 0) par[1] else if (dm$diferencia_media > 0) par[2] else "Empate",
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(salida)) return(data.frame())
  tabla <- do.call(rbind, salida)
  tabla$p_Holm <- NA_real_
  grupos <- split(seq_len(nrow(tabla)), interaction(tabla$muestra,
                                                   tabla$bloque,
                                                   tabla$modelo_1,
                                                   tabla$modelo_2, drop = TRUE))
  for (idx in grupos) {
    tabla$p_Holm[idx] <- stats::p.adjust(tabla$p_valor[idx], method = "holm")
  }
  tabla$diferencia_significativa_5 <- is.finite(tabla$p_Holm) & tabla$p_Holm < 0.05
  tabla
}

#' Ejecutar la validación predictiva completa
#'
#' @param resultado Resultado del análisis con el modelo de trabajo seleccionado.
#' @param conteos Conteos diarios originales en escala natural.
#' @param fechas Fechas alineadas con los conteos.
#' @param fecha_intervencion Fecha conocida de intervención.
#' @param horizonte Horizonte máximo de pronóstico.
#' @param origenes_por_bloque Orígenes consecutivos en tres bloques: prepandemia,
#'   alrededor de la intervencion y tramo reciente.
#' @param ventana_deslizante Longitud de ventana fija para sensibilidad, en días.
#' @param tolerancia_cobertura Tolerancia absoluta frente a cobertura nominal.
#' @param carpeta_salidas Carpeta de tablas y objetos.
#' @param carpeta_figuras Carpeta de figuras.
#' @return Lista con pronosticos, metricas, cobertura, DM y sensibilidad.
ejecutar_validacion <- function(resultado, conteos, fechas,
                                      fecha_intervencion = as.Date("2020-03-21"),
                                      horizonte = 14L,
                                      origenes_por_bloque = 25L,
                                      ventana_deslizante = 730L,
                                      tolerancia_cobertura = 0.05,
                                      carpeta_salidas = NULL,
                                      carpeta_figuras = NULL,
                                      forzar = FALSE) {
  if (!is.list(resultado) || !identical(resultado$estado, "finalizado")) {
    stop("La validación requiere un análisis finalizado con un modelo seleccionado.",
         call. = FALSE)
  }
  fechas <- as.Date(fechas)
  conteos <- as.numeric(conteos)
  if (length(fechas) != length(conteos) || any(!is.finite(conteos)) ||
      any(conteos <= 0)) {
    stop("'fechas' y 'conteos' deben estar alineados; los conteos deben ser positivos y finitos.",
         call. = FALSE)
  }
  if (is.null(carpeta_salidas)) carpeta_salidas <- file.path(resultado$raiz_proyecto, "salidas")
  if (is.null(carpeta_figuras)) carpeta_figuras <- file.path(resultado$raiz_proyecto, "figs")
  dir.create(carpeta_salidas, recursive = TRUE, showWarnings = FALSE)
  dir.create(carpeta_figuras, recursive = TRUE, showWarnings = FALSE)

  # Caché reproducible: se invalida al cambiar datos, orden final, código o
  # parámetros del protocolo de validación.
  archivo_datos <- file.path(resultado$raiz_proyecto, "datos", "incidentes_viales_motos.xlsx")
  archivos_codigo <- sort(list.files(file.path(resultado$raiz_proyecto, "R"),
                                     pattern = "\\.R$", full.names = TRUE))
  archivos_validacion <- c(
    file.path(resultado$raiz_proyecto, "analisis", "funciones_validacion.R"),
    file.path(resultado$raiz_proyecto, "analisis", "ejecutar_validacion.R")
  )
  archivo_config <- file.path(resultado$raiz_proyecto, "config", "decisiones_analisis.R")
  archivos_firma <- c(archivo_datos, archivos_codigo, archivos_validacion,
                      if (file.exists(archivo_config)) archivo_config)
  archivos_firma <- archivos_firma[file.exists(archivos_firma)]
  hashes <- if (length(archivos_firma)) {
    stats::setNames(unname(tools::md5sum(archivos_firma)),
                    basename(archivos_firma))
  } else character()
  firma <- list(
    version = 6L, hashes = hashes,
    modelo = resultado$modelo_final_nombre,
    fechas = range(fechas),
    fecha_intervencion = as.Date(fecha_intervencion),
    horizonte = as.integer(horizonte),
    origenes_por_bloque = as.integer(origenes_por_bloque),
    ventana_deslizante = as.integer(ventana_deslizante),
    tolerancia_cobertura = as.numeric(tolerancia_cobertura),
    R = getRversion(),
    forecast = as.character(utils::packageVersion("forecast")),
    tsoutliers = as.character(utils::packageVersion("tsoutliers"))
  )
  archivo_cache <- file.path(carpeta_salidas, "validacion_pronosticos.rds")

  # La identidad de checkpoint deriva de la firma completa (datos, código,
  # modelo, protocolo y versiones), no del nombre del archivo ni de la fecha.
  archivo_firma_tmp <- tempfile("firma_validacion_", fileext = ".rds")
  saveRDS(firma, archivo_firma_tmp, version = 3)
  id_firma <- unname(tools::md5sum(archivo_firma_tmp))
  unlink(archivo_firma_tmp)
  carpeta_checkpoint <- file.path(carpeta_salidas, "validacion_checkpoint",
                                  id_firma)
  if (isTRUE(forzar) && dir.exists(carpeta_checkpoint)) {
    unlink(carpeta_checkpoint, recursive = TRUE, force = TRUE)
  }

  if (!isTRUE(forzar) && file.exists(archivo_cache)) {
    cache_previo <- tryCatch(readRDS(archivo_cache), error = function(e) NULL)
    if (is.list(cache_previo) && identical(cache_previo$firma, firma)) {
      message("Validación predictiva: se reutilizan los resultados en caché (firma idéntica).")
      return(cache_previo$resultado)
    }
  }

  origenes <- crear_origenes_validacion(
    fechas, fecha_intervencion, horizonte = horizonte,
    n_por_bloque = origenes_por_bloque,
    minimo_entrenamiento = max(730L, 7L * 30L)
  )
  message("Validación predictiva: ", nrow(origenes), " orígenes (",
          origenes_por_bloque, " prepandemia, ", origenes_por_bloque,
          " alrededor de 2020 y ", origenes_por_bloque,
          " recientes), horizonte maximo ", horizonte, ".")

  pronosticos_expansiva <- backtest_origen_movil(
    resultado, conteos, fechas, origenes, horizonte,
    ventana = "expansiva", modelos = c("SARIMA", "ETS", "Naive estacional"),
    fecha_intervencion = fecha_intervencion,
    umbral_atipicos = resultado$decisiones$umbral_atipicos,
    checkpoint_dir = file.path(carpeta_checkpoint, "expansiva"),
    firma = firma, n_workers = 2L
  )
  pronosticos_deslizante <- backtest_origen_movil(
    resultado, conteos, fechas, origenes, horizonte,
    ventana = "deslizante", longitud_ventana = ventana_deslizante,
    modelos = c("SARIMA", "ETS", "Naive estacional"), fecha_intervencion = fecha_intervencion,
    umbral_atipicos = resultado$decisiones$umbral_atipicos,
    checkpoint_dir = file.path(carpeta_checkpoint, "deslizante"),
    firma = firma, n_workers = 2L
  )

  metricas <- metricas_por_horizonte(pronosticos_expansiva, "Todos los origenes")
  metricas_periodo <- do.call(rbind, lapply(
    split(pronosticos_expansiva, pronosticos_expansiva$bloque),
    function(d) metricas_por_horizonte(d, unique(as.character(d$bloque))[1])
  ))
  cobertura <- cobertura_por_horizonte(pronosticos_expansiva,
                                       tolerancia = tolerancia_cobertura)
  cobertura_periodo <- do.call(rbind, lapply(
    split(pronosticos_expansiva, pronosticos_expansiva$bloque),
    function(d) {
      tab <- cobertura_por_horizonte(d, tolerancia = tolerancia_cobertura)
      tab$periodo <- unique(as.character(d$bloque))[1]
      tab
    }
  ))

  # DM se calcula por bloque temporal consecutivo. El bloque de marzo de 2020
  # y el de 2021 no se concatenan como si los origenes fueran contiguos.
  dm_completa <- comparar_dm_origenes(pronosticos_expansiva, "Todos los periodos")
  pronosticos_sin_2020 <- pronosticos_expansiva[
    as.integer(format(pronosticos_expansiva$fecha_objetivo, "%Y")) != 2020L,
    , drop = FALSE
  ]
  metricas_sin_2020 <- metricas_por_horizonte(pronosticos_sin_2020,
                                               "Sin objetivos de 2020")
  cobertura_sin_2020 <- cobertura_por_horizonte(
    pronosticos_sin_2020, tolerancia = tolerancia_cobertura
  )
  dm_sin_2020 <- comparar_dm_origenes(pronosticos_sin_2020, "Sin objetivos de 2020")

  # Sensibilidad 1: ventana expansiva frente a una ventana fija de 730 dias.
  metricas_expansiva <- metricas_por_horizonte(pronosticos_expansiva, "Expansiva")
  metricas_deslizante <- metricas_por_horizonte(pronosticos_deslizante, "Deslizante")
  metricas_ventana <- rbind(metricas_expansiva, metricas_deslizante)
  sensibilidad_ventana <- merge(
    metricas_expansiva[, setdiff(names(metricas_expansiva), "n_origenes"), drop = FALSE],
    metricas_deslizante[, setdiff(names(metricas_deslizante), "n_origenes"), drop = FALSE],
    by = c("modelo", "horizonte"), suffixes = c("_expansiva", "_deslizante")
  )
  sensibilidad_ventana$diferencia_MASE_pct <- 100 *
    (sensibilidad_ventana$MASE_deslizante - sensibilidad_ventana$MASE_expansiva) /
    sensibilidad_ventana$MASE_expansiva

  # La sensibilidad debe mostrar precision y calibracion para los tres metodos.
  cobertura_expansiva <- cobertura_por_horizonte(
    pronosticos_expansiva, tolerancia = tolerancia_cobertura
  )
  cobertura_deslizante <- cobertura_por_horizonte(
    pronosticos_deslizante, tolerancia = tolerancia_cobertura
  )
  columnas_cobertura <- c("modelo", "horizonte", "n_origenes", "n_validos80", "n_validos95",
                          "cobertura80", "cobertura95", "ancho80", "ancho95",
                          "cumple80", "cumple95", "cumple_ambas")
  sensibilidad_ventana <- merge(
    sensibilidad_ventana,
    cobertura_expansiva[, columnas_cobertura],
    by = c("modelo", "horizonte"), suffixes = c("", "_cobertura_expansiva")
  )
  sensibilidad_ventana <- merge(
    sensibilidad_ventana,
    cobertura_deslizante[, columnas_cobertura],
    by = c("modelo", "horizonte"), suffixes = c("_expansiva", "_deslizante")
  )
  sensibilidad_ventana$diferencia_cobertura80_pp <- 100 *
    (sensibilidad_ventana$cobertura80_deslizante - sensibilidad_ventana$cobertura80_expansiva)
  sensibilidad_ventana$diferencia_cobertura95_pp <- 100 *
    (sensibilidad_ventana$cobertura95_deslizante - sensibilidad_ventana$cobertura95_expansiva)

  # Sensibilidad 2: comparar los resultados con todos los objetivos frente a
  # excluir los objetivos ocurridos durante 2020. Se conserva tambien el
  # resumen separado por bloque para facilitar una lectura temporal.
  metricas_completas_sarima <- metricas[metricas$modelo == "SARIMA", , drop = FALSE]
  metricas_sin_2020_sarima <- metricas_sin_2020[metricas_sin_2020$modelo == "SARIMA", , drop = FALSE]
  sensibilidad_periodo <- merge(
    metricas_completas_sarima[, setdiff(names(metricas_completas_sarima), "n_origenes"), drop = FALSE],
    metricas_sin_2020_sarima[, setdiff(names(metricas_sin_2020_sarima), "n_origenes"), drop = FALSE],
    by = c("modelo", "horizonte"), suffixes = c("_con_2020", "_sin_2020")
  )
  sensibilidad_periodo$diferencia_MASE_pct <- 100 *
    (sensibilidad_periodo$MASE_sin_2020 - sensibilidad_periodo$MASE_con_2020) /
    sensibilidad_periodo$MASE_con_2020

  cobertura_completa_sarima <- cobertura[
    cobertura$modelo == "SARIMA", , drop = FALSE
  ]
  cobertura_sin_2020_sarima <- cobertura_sin_2020[
    cobertura_sin_2020$modelo == "SARIMA", , drop = FALSE
  ]
  sensibilidad_periodo <- merge(
    sensibilidad_periodo,
    cobertura_completa_sarima[, c("horizonte", "n_origenes", "n_validos80", "n_validos95",
                                  "cobertura80", "cobertura95", "ancho80", "ancho95",
                                  "cumple80", "cumple95", "cumple_ambas")],
    by = "horizonte", suffixes = c("", "_cobertura_completa")
  )
  sensibilidad_periodo <- merge(
    sensibilidad_periodo,
    cobertura_sin_2020_sarima[, c("horizonte", "n_origenes", "n_validos80", "n_validos95",
                                  "cobertura80", "cobertura95", "ancho80", "ancho95",
                                  "cumple80", "cumple95", "cumple_ambas")],
    by = "horizonte", suffixes = c("_completa", "_sin_2020")
  )
  sensibilidad_periodo$diferencia_cobertura80_pp <- 100 *
    (sensibilidad_periodo$cobertura80_sin_2020 - sensibilidad_periodo$cobertura80_completa)
  sensibilidad_periodo$diferencia_cobertura95_pp <- 100 *
    (sensibilidad_periodo$cobertura95_sin_2020 - sensibilidad_periodo$cobertura95_completa)

  # Regla conservadora de horizonte operativo: desde h=7, todos los horizontes
  # consecutivos hasta H deben cumplir simultaneamente ambas coberturas.
  horizonte_admisible <- do.call(rbind, lapply(split(cobertura, cobertura$modelo), function(d) {
    d <- d[order(d$horizonte), , drop = FALSE]
    hs <- if (as.integer(horizonte) >= 7L) {
      seq.int(7L, min(14L, as.integer(horizonte)))
    } else integer()
    filas <- match(hs, d$horizonte)
    pasan <- !is.na(filas) & d$cumple_ambas[filas]
    pasan[is.na(pasan)] <- FALSE
    consecutivos <- cumprod(as.integer(pasan)) == 1L
    admitidos <- hs[consecutivos]
    data.frame(
      modelo = d$modelo[1],
      mayor_horizonte_admisible = if (length(admitidos)) max(admitidos) else NA_integer_,
      tolerancia_cobertura = tolerancia_cobertura,
      criterio = paste0("Todos los horizontes consecutivos desde 7 hasta H cumplen ambas coberturas, cada una a no mas de ",
                        100 * tolerancia_cobertura,
                        " puntos porcentuales del nivel nominal; regla descriptiva"),
      stringsAsFactors = FALSE
    )
  }))
  horizonte_admisible <- horizonte_admisible[
    order(horizonte_admisible$modelo), , drop = FALSE
  ]
  cobertura$horizonte_admisible_7_14 <- vapply(seq_len(nrow(cobertura)), function(i) {
    h_modelo <- horizonte_admisible$mayor_horizonte_admisible[
      match(cobertura$modelo[i], horizonte_admisible$modelo)
    ]
    is.finite(h_modelo) && cobertura$horizonte[i] >= 7L &&
      cobertura$horizonte[i] <= h_modelo
  }, logical(1))

  promedio_mase <- aggregate(MASE ~ modelo, metricas, mean)
  ganador_mase <- promedio_mase$modelo[which.min(promedio_mase$MASE)]
  sarima_errors <- pronosticos_expansiva[
    pronosticos_expansiva$modelo == "SARIMA", , drop = FALSE
  ]
  fallos_tso <- length(unique(sarima_errors$id_origen[
    grepl("TSO no convergio", sarima_errors$estado_deteccion)
  ]))
  resumen <- data.frame(
    elemento = c("Modelo SARIMA evaluado", "Numero total de origenes",
                 "Origenes prepandemia de 2019",
                 "Origenes alrededor de la intervencion de 2020",
                 "Origenes del regimen reciente", "Horizonte maximo",
                 "Ventana deslizante en dias", "Lambda Box-Cox reestimado por origen",
                 "Forma de intervencion reestimada por origen despues de ocurrida",
                 "Deteccion Chen-Liu por origen", "Origenes con fallo de TSO (ventana expansiva)",
                 "Tolerancia descriptiva de cobertura", "Modelo con menor MASE promedio expansivo"),
    valor = c(resultado$modelo_final_nombre, nrow(origenes),
              sum(origenes$bloque == "Prepandemia 2019"),
              sum(origenes$bloque == "Intervencion 2020"),
              sum(origenes$bloque == "Regimen reciente 2021"), horizonte,
              ventana_deslizante, "Si, con los datos disponibles en cada origen",
              "Si, solo si la fecha del evento ya habia ocurrido",
              "Si, solo con el entrenamiento de cada origen", fallos_tso,
              tolerancia_cobertura, ganador_mase),
    stringsAsFactors = FALSE
  )

  escribir <- function(x, archivo) {
    utils::write.csv(x, file.path(carpeta_salidas, archivo), row.names = FALSE,
                     fileEncoding = "UTF-8")
  }
  escribir(origenes, "validacion_origenes.csv")
  escribir(pronosticos_expansiva, "validacion_pronosticos_origen_movil.csv")
  escribir(metricas, "validacion_metricas_horizonte.csv")
  escribir(metricas_periodo, "validacion_metricas_por_periodo.csv")
  escribir(metricas_sin_2020, "validacion_metricas_sin_2020.csv")
  escribir(cobertura, "validacion_cobertura_intervalos.csv")
  escribir(cobertura_periodo, "validacion_cobertura_por_periodo.csv")
  escribir(cobertura_deslizante, "validacion_cobertura_deslizante.csv")
  escribir(cobertura_sin_2020, "validacion_cobertura_sin_2020.csv")
  escribir(dm_completa, "validacion_diebold_mariano_completa.csv")
  escribir(dm_sin_2020, "validacion_diebold_mariano_sin_2020.csv")
  escribir(metricas_ventana, "validacion_metricas_ventana.csv")
  escribir(sensibilidad_ventana, "validacion_sensibilidad_ventana.csv")
  escribir(sensibilidad_periodo, "validacion_sensibilidad_periodo.csv")
  escribir(horizonte_admisible, "validacion_horizonte_admisible.csv")
  escribir(resumen, "validacion_resumen.csv")
  escribir(pronosticos_deslizante,
           "validacion_pronosticos_deslizante.csv")

  resultado_validacion <- list(
    origenes = origenes,
    pronosticos = pronosticos_expansiva,
    pronosticos_deslizante = pronosticos_deslizante,
    metricas = metricas,
    metricas_periodo = metricas_periodo,
    metricas_sin_2020 = metricas_sin_2020,
    metricas_ventana = metricas_ventana,
    cobertura = cobertura,
    cobertura_periodo = cobertura_periodo,
    cobertura_deslizante = cobertura_deslizante,
    cobertura_sin_2020 = cobertura_sin_2020,
    horizonte_admisible = horizonte_admisible,
    dm_completa = dm_completa,
    dm_sin_2020 = dm_sin_2020,
    sensibilidad_ventana = sensibilidad_ventana,
    sensibilidad_periodo = sensibilidad_periodo,
    ganador_mase = ganador_mase,
    resumen = resumen,
    configuracion = list(
      horizonte = horizonte,
      origenes_por_bloque = origenes_por_bloque,
      ventana_deslizante = ventana_deslizante,
      tolerancia_cobertura = tolerancia_cobertura
    )
  )

  # Curva MASE por horizonte.
  modelos_grafico <- unique(metricas$modelo)
  grDevices::png(file.path(carpeta_figuras, "05_validacion_MASE.png"),
                 width = 1200, height = 760, res = 130)
  op <- graphics::par(mar = c(5, 5, 3, 1))
  rango <- range(metricas$MASE, finite = TRUE)
  graphics::plot(NA, xlim = range(metricas$horizonte), ylim = rango,
                 xlab = "Horizonte (dias)", ylab = "MASE",
                 main = "Error absoluto medio escalado por horizonte")
  for (m in modelos_grafico) {
    d <- metricas[metricas$modelo == m, , drop = FALSE]
    graphics::lines(d$horizonte, d$MASE, type = "b", pch = 19)
  }
  graphics::legend("topleft", legend = modelos_grafico, lty = 1, pch = 19,
                   bty = "n")
  graphics::par(op)
  grDevices::dev.off()

  grDevices::png(file.path(carpeta_figuras, "06_validacion_RMSE.png"),
                 width = 1200, height = 760, res = 130)
  op <- graphics::par(mar = c(5, 5, 3, 1))
  rango <- range(metricas$RMSE, finite = TRUE)
  graphics::plot(NA, xlim = range(metricas$horizonte), ylim = rango,
                 xlab = "Horizonte (dias)", ylab = "RMSE",
                 main = "Raiz del error cuadratico medio por horizonte")
  for (m in modelos_grafico) {
    d <- metricas[metricas$modelo == m, , drop = FALSE]
    graphics::lines(d$horizonte, d$RMSE, type = "b", pch = 19)
  }
  graphics::legend("topleft", legend = modelos_grafico, lty = 1, pch = 19,
                   bty = "n")
  graphics::par(op)
  grDevices::dev.off()

  # Cobertura de SARIMA, separando los dos niveles nominales.
  grDevices::png(file.path(carpeta_figuras, "07_validacion_cobertura.png"),
                 width = 1200, height = 760, res = 130)
  op <- graphics::par(mar = c(5, 5, 3, 1))
  graficar <- cobertura[cobertura$modelo == "SARIMA", , drop = FALSE]
  graphics::plot(graficar$horizonte, graficar$cobertura80, type = "b", pch = 19,
                 ylim = c(0, 1), xlab = "Horizonte (dias)", ylab = "Cobertura empirica",
                 main = "Cobertura empirica de los intervalos SARIMA")
  graphics::lines(graficar$horizonte, graficar$cobertura95, type = "b", pch = 17)
  graphics::abline(h = c(0.80, 0.95), lty = 2, col = "gray40")
  graphics::legend("bottomleft", legend = c("Empirica 80%", "Empirica 95%",
                                               "Nominal 80%", "Nominal 95%"),
                   lty = c(1, 1, 2, 2), pch = c(19, 17, NA, NA), bty = "n")
  graphics::par(op)
  grDevices::dev.off()

  # Persistir cache junto con la firma para permitir renderizados posteriores.
  saveRDS(list(firma = firma, resultado = resultado_validacion),
          archivo_cache, version = 3)
  resultado_validacion
}
