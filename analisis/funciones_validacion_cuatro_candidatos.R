# -----------------------------------------------------------------------------
# Validacion predictiva de cuatro candidatos: dos SARIMAX, ETS y naive semanal.
# Cada origen utiliza exclusivamente observaciones pasadas. Los SARIMAX
# redetectan atipicos en su propio entrenamiento con orden fijo y xreg calendario.
# -----------------------------------------------------------------------------

especificaciones_sarimax_validacion <- function() {
  list(
    list(
      id = "SARIMAX_MA_estacional",
      modelo = "SARIMAX(1,1,1)(0,0,1)[7]",
      order = c(1L, 1L, 1L),
      seasonal = c(0L, 0L, 1L)
    ),
    list(
      id = "SARIMAX_AR_estacional",
      modelo = "SARIMAX(1,1,1)(1,0,0)[7]",
      order = c(1L, 1L, 1L),
      seasonal = c(1L, 0L, 0L)
    )
  )
}

crear_origenes_validacion_cuatro <- function(fechas,
                                              fecha_intervencion = as.Date("2020-03-21"),
                                              horizonte = 14L,
                                              origenes_por_bloque = 25L,
                                              minimo_entrenamiento = 730L,
                                              fecha_inicio_pre = as.Date("2019-11-01")) {
  fechas <- as.Date(fechas)
  horizonte <- as.integer(horizonte)
  origenes_por_bloque <- as.integer(origenes_por_bloque)
  minimo_entrenamiento <- as.integer(minimo_entrenamiento)
  if (!length(fechas) || anyNA(fechas) || anyDuplicated(fechas) ||
      is.unsorted(fechas, strictly = TRUE) ||
      (length(fechas) > 1L && any(diff(fechas) != 1))) {
    stop("Las fechas deben formar un calendario diario completo y ordenado.", call. = FALSE)
  }
  idx_evento <- match(as.Date(fecha_intervencion), fechas)
  idx_pre <- match(as.Date(fecha_inicio_pre), fechas)
  if (is.na(idx_evento) || is.na(idx_pre)) {
    stop("No se encontraron las fechas de referencia para construir los bloques.", call. = FALSE)
  }
  if (origenes_por_bloque < 25L || horizonte < 1L) {
    stop("El protocolo requiere al menos 25 origenes por bloque y horizonte positivo.", call. = FALSE)
  }

  origenes_pre <- idx_pre + seq_len(origenes_por_bloque) - 1L
  inicio_evento <- idx_evento - floor(origenes_por_bloque / 2L)
  origenes_evento <- inicio_evento + seq_len(origenes_por_bloque) - 1L
  fin_reciente <- length(fechas) - horizonte
  inicio_reciente <- fin_reciente - origenes_por_bloque + 1L
  origenes_recientes <- seq.int(inicio_reciente, fin_reciente)
  indices <- c(origenes_pre, origenes_evento, origenes_recientes)
  bloques <- c(
    rep("Prepandemia 2019", length(origenes_pre)),
    rep("Transicion de restricciones 2020", length(origenes_evento)),
    rep("Regimen reciente 2021", length(origenes_recientes))
  )
  if (any(indices <= minimo_entrenamiento) || any(indices + horizonte > length(fechas)) ||
      anyDuplicated(indices)) {
    stop("La muestra no permite formar los 75 origenes con el entrenamiento y horizonte definidos.",
         call. = FALSE)
  }
  data.frame(
    id_origen = seq_along(indices),
    indice_origen = as.integer(indices),
    fecha_origen = fechas[indices],
    bloque = bloques,
    stringsAsFactors = FALSE
  )
}

extraer_intervalo_forecast_cuatro <- function(matriz, nivel, n) {
  if (is.null(matriz)) return(rep(NA_real_, n))
  m <- as.matrix(matriz)
  if (nrow(m) != n) stop("La matriz de intervalos no coincide con el horizonte.", call. = FALSE)
  cn <- colnames(m)
  j <- if (!is.null(cn)) {
    which(grepl(paste0(nivel, "%"), cn, fixed = TRUE))[1L]
  } else NA_integer_
  if (is.na(j) || !length(j)) {
    j <- if (nivel == 80) 1L else 2L
  }
  if (j > ncol(m)) return(rep(NA_real_, n))
  as.numeric(m[, j])
}

revertir_forecast_boxcox_cuatro <- function(fc, lambda, horizonte) {
  media_bc <- as.numeric(fc$mean)
  if (length(media_bc) != horizonte) {
    stop("El pronostico Box-Cox no devolvio el horizonte solicitado.", call. = FALSE)
  }
  se <- if (!is.null(fc$se)) as.numeric(fc$se) else rep(NA_real_, horizonte)
  fvar <- if (length(se) == horizonte && all(is.finite(se))) se^2 else NULL
  media <- tryCatch(
    forecast::InvBoxCox(media_bc, lambda = lambda, biasadj = TRUE, fvar = fvar),
    error = function(e) forecast::InvBoxCox(media_bc, lambda = lambda)
  )
  transformar_limite <- function(z) {
    z <- as.numeric(z)
    if (abs(lambda) < 1e-8) return(exp(z))
    frontera <- -1 / lambda
    if (lambda > 0) z <- pmax(z, frontera + 1e-8) else z <- pmin(z, frontera - 1e-8)
    forecast::InvBoxCox(z, lambda = lambda)
  }
  list(
    media = pmax(0, as.numeric(media)),
    lower80 = pmax(0, transformar_limite(extraer_intervalo_forecast_cuatro(fc$lower, 80, horizonte))),
    upper80 = pmax(0, transformar_limite(extraer_intervalo_forecast_cuatro(fc$upper, 80, horizonte))),
    lower95 = pmax(0, transformar_limite(extraer_intervalo_forecast_cuatro(fc$lower, 95, horizonte))),
    upper95 = pmax(0, transformar_limite(extraer_intervalo_forecast_cuatro(fc$upper, 95, horizonte)))
  )
}

proyectar_efectos_atipicos_futuros_cuatro <- function(tso, n_train, horizonte,
                                                        delta_TC = 0.7,
                                                        periodo = 7L) {
  out <- as.data.frame(tso$outliers, stringsAsFactors = FALSE)
  if (!nrow(out)) return(rep(0, as.integer(horizonte)))
  requeridas <- c("type", "ind", "coefhat")
  if (!all(requeridas %in% names(out))) {
    stop("Los atipicos retenidos no contienen type, ind y coefhat para proyectar sus efectos.",
         call. = FALSE)
  }
  tipos <- as.character(out$type)
  indices <- as.integer(out$ind)
  coeficientes <- as.numeric(out$coefhat)
  if (anyNA(tipos) || any(!nzchar(tipos)) || anyNA(indices) ||
      any(indices < 1L | indices > n_train) || any(!is.finite(coeficientes))) {
    stop("La tabla de atipicos contiene tipos, indices o efectos no validos.", call. = FALSE)
  }
  pars <- tso$pars
  if (any(tipos == "IO") && is.null(pars)) {
    stop("Hay atipicos IO, pero no se recuperaron los polinomios AR/MA para proyectar sus efectos.",
         call. = FALSE)
  }
  mo <- data.frame(type = tipos, ind = indices, coefhat = coeficientes,
                   stringsAsFactors = FALSE)
  efectos_unitarios <- tryCatch(
    tsoutliers::outliers.effects(
      mo = mo, n = as.integer(n_train + horizonte), weights = FALSE,
      delta = delta_TC, pars = pars, freq = as.integer(periodo)
    ),
    error = function(e) stop("No fue posible proyectar los efectos futuros AO/IO/LS/TC: ",
                             conditionMessage(e), call. = FALSE)
  )
  efectos_unitarios <- as.matrix(efectos_unitarios)
  if (nrow(efectos_unitarios) != n_train + horizonte ||
      ncol(efectos_unitarios) != nrow(out) || any(!is.finite(efectos_unitarios))) {
    stop("La matriz de efectos proyectados no coincide con el entrenamiento, horizonte y atipicos.",
         call. = FALSE)
  }
  nombres_esperados <- paste0(tipos, indices)
  if (is.null(colnames(efectos_unitarios)) || any(!nzchar(colnames(efectos_unitarios)))) {
    colnames(efectos_unitarios) <- nombres_esperados
  } else if (!identical(as.character(colnames(efectos_unitarios)), nombres_esperados)) {
    stop("El orden de efectos proyectados no coincide con los atipicos retenidos.", call. = FALSE)
  }
  futuro <- seq.int(n_train + 1L, n_train + horizonte)
  contribucion <- as.numeric(efectos_unitarios[futuro, , drop = FALSE] %*% coeficientes)
  if (length(contribucion) != horizonte || any(!is.finite(contribucion))) {
    stop("La contribucion futura de atipicos no es finita o no coincide con el horizonte.",
         call. = FALSE)
  }
  contribucion
}

# Ejecuta una simulacion con semilla fija y restaura el estado aleatorio global.
# Esto permite que el bootstrap sea reproducible sin alterar simulaciones posteriores.
con_semilla_bootstrap_cuatro <- function(seed, expr) {
  expr <- substitute(expr)
  envir <- parent.frame()
  habia_semilla <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (habia_semilla) {
    semilla_original <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit({
    if (habia_semilla) {
      assign(".Random.seed", semilla_original, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  eval(expr, envir = envir)
}

pronosticar_sarimax_candidato_origen <- function(spec, conteos, fechas,
                                                  indices_train, indices_future,
                                                  xreg_calendario,
                                                  fecha_intervencion,
                                                  lambda,
                                                  umbral_atipicos = 3.5,
                                                  delta_TC = 0.7,
                                                  maxit_atipicos = 1L,
                                                  maxit_iloop = 4L,
                                                  maxit_oloop = 4L,
                                                  periodo = 7L,
                                                  bootstrap_npaths = 0L,
                                                  bootstrap_seed = 20261210L) {
  fechas_train <- fechas[indices_train]
  fechas_future <- fechas[indices_future]
  y_train <- as.numeric(conteos[indices_train])
  if (any(!is.finite(y_train)) || any(y_train <= 0)) {
    stop("El entrenamiento SARIMAX contiene valores no positivos o no finitos.", call. = FALSE)
  }
  bootstrap_npaths <- as.integer(bootstrap_npaths)
  bootstrap_seed <- as.integer(bootstrap_seed)
  if (length(bootstrap_npaths) != 1L || is.na(bootstrap_npaths) || bootstrap_npaths < 0L) {
    stop("bootstrap_npaths debe ser cero (desactivado) o un entero positivo.", call. = FALSE)
  }
  if (length(bootstrap_seed) != 1L || is.na(bootstrap_seed)) {
    stop("bootstrap_seed debe ser un entero válido.", call. = FALSE)
  }
  y_bc <- forecast::BoxCox(y_train, lambda = lambda)
  y_bc_ts <- stats::ts(as.numeric(y_bc), frequency = periodo)

  xreg_train <- as.matrix(xreg_calendario[indices_train, , drop = FALSE])
  xreg_future <- as.matrix(xreg_calendario[indices_future, , drop = FALSE])
  intervencion_incluida <- max(fechas_train) >= as.Date(fecha_intervencion)
  if (intervencion_incluida) {
    ls_train <- as.numeric(fechas_train >= as.Date(fecha_intervencion))
    ls_future <- as.numeric(fechas_future >= as.Date(fecha_intervencion))
    xreg_train <- cbind(xreg_train, LS_cuarentena_2020_03_21 = ls_train)
    xreg_future <- cbind(xreg_future, LS_cuarentena_2020_03_21 = ls_future)
  }
  if (!identical(colnames(xreg_train), colnames(xreg_future)) ||
      any(!is.finite(xreg_train)) || any(!is.finite(xreg_future))) {
    stop("Los regresores de entrenamiento y futuro no están alineados.", call. = FALSE)
  }

  tso <- tryCatch(
    ajustar_tso_rango_completo(
      y = y_bc_ts,
      xreg = xreg_train,
      cval = umbral_atipicos,
      delta = delta_TC,
      types = c("AO", "IO", "LS", "TC"),
      maxit = maxit_atipicos,
      maxit.iloop = maxit_iloop,
      maxit.oloop = maxit_oloop,
      args.tsmethod = list(
        order = as.integer(spec$order),
        seasonal = list(order = as.integer(spec$seasonal), period = as.integer(periodo)),
        method = "ML",
        include.mean = FALSE,
        optim.control = list(maxit = 1000L, reltol = 1e-8)
      )
    ),
    error = function(e) e
  )

  y_ajustada <- as.numeric(y_bc)
  n_atipicos <- NA_integer_
  estado_tso <- "TSO no ejecutado"
  eventos <- data.frame()
  if (inherits(tso, "error")) {
    stop("Chen-Liu fallo en este origen; no se sustituira por un ajuste sin atipicos: ",
         conditionMessage(tso), call. = FALSE)
  }
  y_candidata <- if (is.null(tso$yadj)) as.numeric(y_bc) else as.numeric(tso$yadj)
  if (length(y_candidata) != length(y_bc) || any(!is.finite(y_candidata))) {
    stop("Chen-Liu devolvio una serie ajustada invalida en este origen.", call. = FALSE)
  }
  y_ajustada <- y_candidata
  out <- as.data.frame(tso$outliers, stringsAsFactors = FALSE)
  n_atipicos <- nrow(out)
  estado_tso <- if (n_atipicos == 0L) "TSO OK; sin atipicos retenidos" else
    "TSO OK; efectos estimados solo con el entrenamiento"
  if (nrow(out)) {
    if (!all(c("ind", "type") %in% names(out))) {
      stop("La tabla de Chen-Liu no contiene columnas ind y type.", call. = FALSE)
    }
    ind <- as.integer(out$ind)
    if (anyNA(ind) || any(ind < 1L | ind > length(fechas_train))) {
      stop("Chen-Liu devolvio indices fuera del entrenamiento.", call. = FALSE)
    }
    eventos <- data.frame(
      modelo = spec$modelo,
      fecha_evento = fechas_train[ind],
      tipo = as.character(out$type),
      indice_entrenamiento = ind,
      efecto_estimado = if ("coefhat" %in% names(out)) as.numeric(out$coefhat) else NA_real_,
      estadistico = if ("tstat" %in% names(out)) as.numeric(out$tstat) else NA_real_,
      stringsAsFactors = FALSE
    )
  }

  ajuste <- forecast::Arima(
    stats::ts(y_ajustada, frequency = periodo),
    order = as.integer(spec$order),
    seasonal = list(order = as.integer(spec$seasonal), period = as.integer(periodo)),
    xreg = xreg_train,
    method = "ML",
    include.mean = FALSE,
    include.drift = FALSE,
    include.constant = FALSE,
    optim.control = list(maxit = 1000L, reltol = 1e-8)
  )
  fc <- forecast::forecast(
    ajuste, h = length(indices_future), xreg = xreg_future,
    level = c(80, 95)
  )

  # yadj retira del entrenamiento los efectos identificados por Chen-Liu.
  # Al pronosticar la serie observada, se reincorporan sus trayectorias futuras:
  # AO = cero despues de T; IO = propagacion ARIMA; LS = efecto permanente;
  # TC = decaimiento geometrico. Se suman en escala Box-Cox antes de invertirla.
  efecto_atipicos_futuro <- proyectar_efectos_atipicos_futuros_cuatro(
    tso = tso, n_train = length(y_bc), horizonte = length(indices_future),
    delta_TC = delta_TC, periodo = periodo
  )
  fc$mean <- as.numeric(fc$mean) + efecto_atipicos_futuro
  desplazar_intervalos <- function(m) {
    if (is.null(m)) return(m)
    m <- as.matrix(m)
    if (nrow(m) != length(efecto_atipicos_futuro)) {
      stop("Los intervalos del SARIMAX no coinciden con el horizonte al reincorporar atipicos.",
           call. = FALSE)
    }
    sweep(m, 1L, efecto_atipicos_futuro, "+")
  }
  fc$lower <- desplazar_intervalos(fc$lower)
  fc$upper <- desplazar_intervalos(fc$upper)

  inv <- revertir_forecast_boxcox_cuatro(fc, lambda, length(indices_future))

  # Intervalos percentiles por bootstrap de innovaciones. Se simula desde el
  # ajuste ARIMA en escala Box-Cox, condicionado al historial y a los xreg
  # futuros. Después se reincorpora a cada límite el efecto futuro de los
  # atípicos Chen-Liu y se invierte la transformación, igual que en la banda
  # analítica. El ajuste, sus coeficientes, lambda y los efectos detectados
  # permanecen fijos durante las simulaciones.
  inv_bootstrap <- NULL
  if (bootstrap_npaths > 0L) {
    # Se simula cada trayectoria directamente con simulate.Arima para pasar
    # explícitamente la matriz futura de regresores. Esto garantiza que cada
    # ruta incluya los efectos conocidos de calendario y de la intervención.
    # Las innovaciones se remuestrean con reemplazo desde los residuos del
    # ARIMA ajustado; los percentiles se calculan por horizonte (tipo 8).
    horizonte_boot <- length(indices_future)
    trayectorias_boot <- con_semilla_bootstrap_cuatro(
      bootstrap_seed,
      matrix(
        vapply(seq_len(bootstrap_npaths), function(b) {
          as.numeric(stats::simulate(
            ajuste,
            nsim = horizonte_boot,
            xreg = xreg_future,
            future = TRUE,
            bootstrap = TRUE
          ))
        }, numeric(horizonte_boot)),
        nrow = horizonte_boot,
        ncol = bootstrap_npaths
      )
    )
    if (!is.matrix(trayectorias_boot) ||
        !identical(dim(trayectorias_boot), c(horizonte_boot, bootstrap_npaths)) ||
        any(!is.finite(trayectorias_boot))) {
      stop("El bootstrap SARIMAX produjo trayectorias no finitas o con dimensiones incorrectas.",
           call. = FALSE)
    }
    cuantiles_boot <- function(prob) {
      apply(trayectorias_boot, 1L, stats::quantile,
            probs = prob, na.rm = FALSE, names = FALSE, type = 8)
    }
    fc_boot <- list(
      mean = fc$mean,
      se = fc$se,
      lower = cbind("80%" = cuantiles_boot(0.10),
                    "95%" = cuantiles_boot(0.025)),
      upper = cbind("80%" = cuantiles_boot(0.90),
                    "95%" = cuantiles_boot(0.975))
    )
    # Reincorpora la trayectoria futura estimada de Chen--Liu en la misma
    # escala transformada antes de invertir Box--Cox, como en la banda analítica.
    fc_boot$lower <- desplazar_intervalos(fc_boot$lower)
    fc_boot$upper <- desplazar_intervalos(fc_boot$upper)
    inv_bootstrap <- revertir_forecast_boxcox_cuatro(
      fc_boot, lambda, horizonte_boot
    )
  }

  list(
    pronostico = inv,
    pronostico_bootstrap = inv_bootstrap,
    npaths_bootstrap = bootstrap_npaths,
    semilla_bootstrap = bootstrap_seed,
    n_atipicos = n_atipicos,
    estado_tso = estado_tso,
    intervencion_incluida = intervencion_incluida,
    n_regresores = ncol(xreg_train),
    eventos = eventos,
    efecto_atipicos_futuro_boxcox = efecto_atipicos_futuro,
    sigma = sqrt(ajuste$sigma2)
  )
}

pronosticar_referentes_cuatro_origen <- function(conteos_train, horizonte,
                                                  lambda,
                                                  periodo = 7L) {
  y <- as.numeric(conteos_train)
  if (any(!is.finite(y)) || any(y <= 0)) {
    stop("El entrenamiento de los referentes debe ser positivo y finito.", call. = FALSE)
  }
  y_bc <- forecast::BoxCox(y, lambda = lambda)
  ets_fit <- forecast::ets(stats::ts(y_bc, frequency = periodo), model = "ZZZ")
  ets_fc <- forecast::forecast(ets_fit, h = horizonte, level = c(80, 95))
  ets_inv <- revertir_forecast_boxcox_cuatro(ets_fc, lambda, horizonte)

  naive_fc <- forecast::snaive(
    stats::ts(y, frequency = periodo), h = horizonte, level = c(80, 95)
  )
  naive <- list(
    media = pmax(0, as.numeric(naive_fc$mean)),
    lower80 = pmax(0, extraer_intervalo_forecast_cuatro(naive_fc$lower, 80, horizonte)),
    upper80 = pmax(0, extraer_intervalo_forecast_cuatro(naive_fc$upper, 80, horizonte)),
    lower95 = pmax(0, extraer_intervalo_forecast_cuatro(naive_fc$lower, 95, horizonte)),
    upper95 = pmax(0, extraer_intervalo_forecast_cuatro(naive_fc$upper, 95, horizonte))
  )
  list(ETS = ets_inv, `Ingenuo estacional` = naive)
}

filas_pronostico_cuatro <- function(pr, modelo, spec_id, n_atipicos, estado_tso,
                                    intervencion_incluida, n_regresores,
                                    ids, fechas, observados, escala_mase,
                                    ventana, estado_modelo = "OK",
                                    efecto_atipicos_futuro_boxcox = NULL) {
  media <- if (is.null(pr)) rep(NA_real_, length(observados)) else as.numeric(pr$media)
  if (length(media) != length(observados)) media <- rep(NA_real_, length(observados))
  lo80 <- if (is.null(pr)) rep(NA_real_, length(observados)) else as.numeric(pr$lower80)
  up80 <- if (is.null(pr)) rep(NA_real_, length(observados)) else as.numeric(pr$upper80)
  lo95 <- if (is.null(pr)) rep(NA_real_, length(observados)) else as.numeric(pr$lower95)
  up95 <- if (is.null(pr)) rep(NA_real_, length(observados)) else as.numeric(pr$upper95)
  error <- as.numeric(observados) - media
  efecto_futuro <- if (is.null(efecto_atipicos_futuro_boxcox)) {
    rep(NA_real_, length(observados))
  } else {
    as.numeric(efecto_atipicos_futuro_boxcox)
  }
  if (length(efecto_futuro) != length(observados)) {
    stop("El efecto futuro de atipicos no coincide con las observaciones pronosticadas.", call. = FALSE)
  }
  data.frame(
    id_origen = ids$id_origen,
    bloque = ids$bloque,
    fecha_origen = as.Date(ids$fecha_origen),
    fecha_objetivo = as.Date(fechas),
    horizonte = seq_along(observados),
    ventana = ventana,
    modelo = modelo,
    id_modelo = spec_id,
    lambda = NA_real_,
    n_atipicos_entrenamiento = as.integer(n_atipicos),
    estado_tso = as.character(estado_tso),
    intervencion_LS_incluida = as.logical(intervencion_incluida),
    n_regresores = as.integer(n_regresores),
    efecto_atipicos_futuro_boxcox = efecto_futuro,
    estado_modelo = as.character(estado_modelo),
    observado = as.numeric(observados),
    pronostico = media,
    lower80 = lo80, upper80 = up80,
    lower95 = lo95, upper95 = up95,
    error = error,
    error_absoluto = abs(error),
    MASE_origen = abs(error) / escala_mase,
    escalador_MASE = escala_mase,
    stringsAsFactors = FALSE
  )
}

procesar_origen_validacion_cuatro <- function(i, ctx) {
  origen <- ctx$origenes[i, , drop = FALSE]
  idx <- origen$indice_origen
  inicio <- if (ctx$ventana == "expansiva") 1L else
    max(1L, idx - ctx$longitud_ventana + 1L)
  indices_train <- seq.int(inicio, idx)
  indices_future <- seq.int(idx + 1L, idx + ctx$horizonte)
  train_y <- as.numeric(ctx$conteos[indices_train])
  observado <- as.numeric(ctx$conteos[indices_future])
  fechas_future <- ctx$fechas[indices_future]
  s <- ctx$periodo
  if (length(train_y) < ctx$minimo_entrenamiento || length(train_y) <= s) {
    stop("Entrenamiento demasiado corto en el origen ", as.character(origen$fecha_origen), ".")
  }

  # El perfil Box-Cox se estima de nuevo en cada origen y solo con su
  # entrenamiento. perfil_lambda aplica la regla de referencia anterior
  # a la intervención, pero nunca puede acceder a fechas futuras del origen.
  fechas_train <- ctx$fechas[indices_train]
  perfil_boxcox <- perfil_lambda(
    serie = stats::ts(train_y, frequency = s),
    fechas = fechas_train,
    fecha_intervencion = ctx$fecha_intervencion,
    periodo = s,
    p_aux = ctx$boxcox_p_aux,
    p_sens = ctx$boxcox_p_sens,
    lambda_limites = ctx$boxcox_lambda_limites,
    paso_lambda = ctx$boxcox_paso_lambda
  )
  lambda_train <- as.numeric(perfil_boxcox$lambda_usado)
  if (length(lambda_train) != 1L || !is.finite(lambda_train)) {
    stop("No se obtuvo un lambda Box-Cox valido en el origen ",
         as.character(origen$fecha_origen), ".")
  }

  escala_mase <- mean(abs(train_y[(s + 1L):length(train_y)] -
                            train_y[seq_len(length(train_y) - s)]))
  if (!is.finite(escala_mase) || escala_mase <= 0) {
    stop("El escalador MASE no es positivo en el origen ", as.character(origen$fecha_origen), ".")
  }

  filas <- list()
  eventos <- list()
  for (spec in ctx$modelos_sarimax) {
    ajuste <- tryCatch(
      pronosticar_sarimax_candidato_origen(
        spec = spec,
        conteos = ctx$conteos,
        fechas = ctx$fechas,
        indices_train = indices_train,
        indices_future = indices_future,
        xreg_calendario = ctx$xreg_calendario,
        fecha_intervencion = ctx$fecha_intervencion,
        lambda = lambda_train,
        umbral_atipicos = ctx$umbral_atipicos,
        delta_TC = ctx$delta_TC,
        maxit_atipicos = ctx$maxit_atipicos,
        maxit_iloop = ctx$maxit_iloop,
        maxit_oloop = ctx$maxit_oloop,
        periodo = ctx$periodo
      ),
      error = function(e) e
    )
    if (inherits(ajuste, "error")) {
      filas[[length(filas) + 1L]] <- filas_pronostico_cuatro(
        pr = NULL, modelo = spec$modelo, spec_id = spec$id,
        n_atipicos = NA_integer_, estado_tso = paste0("TSO ERROR / ajuste: ", conditionMessage(ajuste)),
        intervencion_incluida = max(ctx$fechas[indices_train]) >= ctx$fecha_intervencion,
        n_regresores = NA_integer_, ids = origen,
        fechas = fechas_future, observados = observado,
        escala_mase = escala_mase, ventana = ctx$ventana,
        estado_modelo = paste0("ERROR: ", conditionMessage(ajuste))
      )
    } else {
      pr <- ajuste$pronostico
      filas[[length(filas) + 1L]] <- filas_pronostico_cuatro(
        pr = pr, modelo = spec$modelo, spec_id = spec$id,
        n_atipicos = ajuste$n_atipicos, estado_tso = ajuste$estado_tso,
        intervencion_incluida = ajuste$intervencion_incluida,
        n_regresores = ajuste$n_regresores, ids = origen,
        fechas = fechas_future, observados = observado,
        escala_mase = escala_mase, ventana = ctx$ventana,
        estado_modelo = "OK",
        efecto_atipicos_futuro_boxcox = ajuste$efecto_atipicos_futuro_boxcox
      )
      if (nrow(ajuste$eventos)) {
        ev <- ajuste$eventos
        ev$id_origen <- origen$id_origen
        ev$bloque <- origen$bloque
        ev$fecha_origen <- origen$fecha_origen
        ev$ventana <- ctx$ventana
        eventos[[length(eventos) + 1L]] <- ev
      }
    }
  }

  referentes <- tryCatch(
    pronosticar_referentes_cuatro_origen(train_y, ctx$horizonte,
                                         lambda = lambda_train, periodo = s),
    error = function(e) e
  )
  if (inherits(referentes, "error")) {
    for (nombre in c("ETS", "Ingenuo estacional")) {
      filas[[length(filas) + 1L]] <- filas_pronostico_cuatro(
        pr = NULL, modelo = nombre, spec_id = nombre,
        n_atipicos = NA_integer_, estado_tso = "No aplica",
        intervencion_incluida = FALSE, n_regresores = NA_integer_,
        ids = origen, fechas = fechas_future, observados = observado,
        escala_mase = escala_mase, ventana = ctx$ventana,
        estado_modelo = paste0("ERROR: ", conditionMessage(referentes))
      )
    }
  } else {
    for (nombre in names(referentes)) {
      filas[[length(filas) + 1L]] <- filas_pronostico_cuatro(
        pr = referentes[[nombre]], modelo = nombre, spec_id = nombre,
        n_atipicos = NA_integer_, estado_tso = "No aplica a referente",
        intervencion_incluida = FALSE, n_regresores = NA_integer_,
        ids = origen, fechas = fechas_future, observados = observado,
        escala_mase = escala_mase, ventana = ctx$ventana,
        estado_modelo = "OK"
      )
    }
  }
  pronosticos_origen <- do.call(rbind, filas)
  pronosticos_origen$lambda <- lambda_train

  list(
    indice = i,
    pronosticos = pronosticos_origen,
    eventos_entrenamiento = if (length(eventos)) do.call(rbind, eventos) else data.frame()
  )
}

procesar_origen_validacion_cuatro_worker <- function(i) {
  procesar_origen_validacion_cuatro(i, .ctx_validacion_cuatro_worker)
}

guardar_checkpoint_validacion_cuatro <- function(objeto, archivo) {
  carpeta <- dirname(archivo)
  dir.create(carpeta, recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = paste0(basename(archivo), "_"),
                  tmpdir = carpeta, fileext = ".rds")
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  saveRDS(objeto, tmp, version = 3)
  prueba <- tryCatch(readRDS(tmp), error = function(e) e)
  if (inherits(prueba, "error") || !is.list(prueba) ||
      !is.data.frame(prueba$pronosticos)) {
    stop("El checkpoint temporal no pudo verificarse antes de guardarlo.", call. = FALSE)
  }
  # En Windows file.rename puede fallar si el destino existe. El temporal ya
  # está guardado y leído; se reemplaza únicamente un checkpoint inválido.
  if (file.exists(archivo) && !file.remove(archivo)) {
    stop("No se pudo retirar el checkpoint anterior inválido: ", archivo, call. = FALSE)
  }
  if (!file.rename(tmp, archivo)) {
    stop("No se pudo instalar el checkpoint verificado: ", archivo, call. = FALSE)
  }
  invisible(archivo)
}

backtest_ventana_cuatro <- function(ctx, checkpoint_dir, firma, n_workers = 2L) {
  dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
  n <- nrow(ctx$origenes)
  salida <- vector("list", n)
  eventos <- vector("list", n)
  pendientes <- integer(0)
  for (i in seq_len(n)) {
    archivo <- file.path(checkpoint_dir, sprintf("origen_%03d.rds", i))
    z <- if (file.exists(archivo)) tryCatch(readRDS(archivo), error = function(e) NULL) else NULL
    if (is.list(z) && identical(z$firma, firma) &&
        identical(z$ventana, ctx$ventana) && identical(z$id_origen, ctx$origenes$id_origen[i]) &&
        is.data.frame(z$pronosticos)) {
      salida[[i]] <- z$pronosticos
      eventos[[i]] <- z$eventos_entrenamiento
    } else {
      pendientes <- c(pendientes, i)
    }
  }
  message("Ventana ", ctx$ventana, ": ", length(pendientes), " origenes pendientes de ", n, ".")
  if (length(pendientes)) {
    n_workers_real <- min(as.integer(n_workers), length(pendientes))
    if (n_workers_real <= 1L) {
      for (i in pendientes) {
        res <- procesar_origen_validacion_cuatro(i, ctx)
        salida[[i]] <- res$pronosticos
        eventos[[i]] <- res$eventos_entrenamiento
        z <- list(firma = firma, ventana = ctx$ventana,
                  id_origen = ctx$origenes$id_origen[i],
                  pronosticos = res$pronosticos,
                  eventos_entrenamiento = res$eventos_entrenamiento)
        archivo <- file.path(checkpoint_dir, sprintf("origen_%03d.rds", i))
        guardar_checkpoint_validacion_cuatro(z, archivo)
        if (i %% 5L == 0L || i == n) message("  Origen ", i, "/", n, " terminado.")
      }
    } else {
      cl <- parallel::makeCluster(n_workers_real, type = "PSOCK", outfile = "")
      assign(".ctx_validacion_cuatro_worker", ctx, envir = .GlobalEnv)
      on.exit({
        try(parallel::stopCluster(cl), silent = TRUE)
        if (exists(".ctx_validacion_cuatro_worker", envir = .GlobalEnv, inherits = FALSE)) {
          rm(".ctx_validacion_cuatro_worker", envir = .GlobalEnv)
        }
      }, add = TRUE)
      parallel::clusterCall(cl, function() {
        Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
                   MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
        NULL
      })
      funciones <- c(
        "procesar_origen_validacion_cuatro_worker",
        "procesar_origen_validacion_cuatro",
        "pronosticar_sarimax_candidato_origen",
        "proyectar_efectos_atipicos_futuros_cuatro",
        "extraer_intervalo_forecast_cuatro",
        "revertir_forecast_boxcox_cuatro",
        "pronosticar_referentes_cuatro_origen",
        "filas_pronostico_cuatro",
        "perfil_lambda",
        "boxcox_perfil_ar",
        "ajustar_tso_rango_completo"
      )
      faltan_funciones <- funciones[!vapply(funciones, function(nm) {
        exists(nm, envir = .GlobalEnv, inherits = FALSE) &&
          is.function(get(nm, envir = .GlobalEnv, inherits = FALSE))
      }, logical(1))]
      if (length(faltan_funciones)) {
        stop("Faltan funciones requeridas para los workers PSOCK: ",
             paste(faltan_funciones, collapse = ", "), call. = FALSE)
      }
      parallel::clusterExport(cl, funciones, envir = .GlobalEnv)
      parallel::clusterExport(cl, ".ctx_validacion_cuatro_worker", envir = .GlobalEnv)
      res_lista <- parallel::parLapplyLB(cl, pendientes, procesar_origen_validacion_cuatro_worker)
      for (res in res_lista) {
        i <- res$indice
        salida[[i]] <- res$pronosticos
        eventos[[i]] <- res$eventos_entrenamiento
        z <- list(firma = firma, ventana = ctx$ventana,
                  id_origen = ctx$origenes$id_origen[i],
                  pronosticos = res$pronosticos,
                  eventos_entrenamiento = res$eventos_entrenamiento)
        archivo <- file.path(checkpoint_dir, sprintf("origen_%03d.rds", i))
        guardar_checkpoint_validacion_cuatro(z, archivo)
      }
      try(parallel::stopCluster(cl), silent = TRUE)
      if (exists(".ctx_validacion_cuatro_worker", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".ctx_validacion_cuatro_worker", envir = .GlobalEnv)
      }
    }
  }
  list(
    pronosticos = do.call(rbind, salida),
    eventos_entrenamiento = if (any(vapply(eventos, function(x) !is.null(x) && nrow(x) > 0L, logical(1)))) {
      do.call(rbind, Filter(function(x) is.data.frame(x) && nrow(x) > 0L, eventos))
    } else data.frame()
  )
}

clave_grupo_validacion_cuatro <- function(datos, columnas) {
  partes <- lapply(datos[columnas], function(x) {
    if (inherits(x, "Date")) format(x, "%Y-%m-%d") else as.character(x)
  })
  do.call(paste, c(partes, sep = "\r"))
}

filtrar_pronosticos_comunes_cuatro <- function(pronosticos) {
  if (!nrow(pronosticos)) return(pronosticos)
  modelos <- unique(as.character(pronosticos$modelo))
  claves <- c("ventana", "id_origen", "bloque", "fecha_origen", "fecha_objetivo", "horizonte")
  grupos <- split(seq_len(nrow(pronosticos)), clave_grupo_validacion_cuatro(pronosticos, claves))
  claves_completas <- lapply(grupos, function(idx) {
    z <- pronosticos[idx, , drop = FALSE]
    validos <- is.finite(z$pronostico) & is.finite(z$error) & z$estado_modelo == "OK"
    modelos_ok <- unique(as.character(z$modelo[validos]))
    if (length(modelos_ok) == length(modelos) && setequal(modelos_ok, modelos)) {
      z[1L, claves, drop = FALSE]
    } else NULL
  })
  claves_completas <- Filter(Negate(is.null), claves_completas)
  if (!length(claves_completas)) return(pronosticos[FALSE, , drop = FALSE])
  k <- do.call(rbind, claves_completas)
  merge(pronosticos, k, by = claves, all = FALSE, sort = FALSE)
}

resumir_metricas_cuatro <- function(pronosticos, por_bloque = FALSE) {
  d <- filtrar_pronosticos_comunes_cuatro(pronosticos)
  if (!nrow(d)) return(data.frame())
  claves <- if (por_bloque) c("ventana", "bloque", "modelo", "horizonte") else
    c("ventana", "modelo", "horizonte")
  grupos <- split(seq_len(nrow(d)), clave_grupo_validacion_cuatro(d, claves))
  out <- lapply(grupos, function(idx) {
    z <- d[idx, , drop = FALSE]
    den <- abs(z$observado) + abs(z$pronostico)
    data.frame(
      z[1L, claves, drop = FALSE],
      n_pronosticos = nrow(z),
      n_origenes = length(unique(z$id_origen)),
      MAE = mean(abs(z$error)),
      RMSE = sqrt(mean(z$error^2)),
      MASE = mean(z$MASE_origen),
      sesgo = mean(z$error),
      sMAPE_pct = if (all(den == 0)) NA_real_ else mean(ifelse(den == 0, NA_real_, 200 * abs(z$error) / den), na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  ans <- do.call(rbind, out)
  rownames(ans) <- NULL
  ans[do.call(order, ans[claves]), , drop = FALSE]
}

resumir_cobertura_cuatro <- function(pronosticos, por_bloque = FALSE) {
  d <- filtrar_pronosticos_comunes_cuatro(pronosticos)
  if (!nrow(d)) return(data.frame())
  claves <- if (por_bloque) c("ventana", "bloque", "modelo", "horizonte") else
    c("ventana", "modelo", "horizonte")
  grupos <- split(seq_len(nrow(d)), clave_grupo_validacion_cuatro(d, claves))
  out <- lapply(grupos, function(idx) {
    z <- d[idx, , drop = FALSE]
    ok80 <- is.finite(z$lower80) & is.finite(z$upper80)
    ok95 <- is.finite(z$lower95) & is.finite(z$upper95)
    data.frame(
      z[1L, claves, drop = FALSE],
      n = nrow(z),
      n_intervalos80 = sum(ok80),
      n_intervalos95 = sum(ok95),
      cobertura80 = if (any(ok80)) mean(z$observado[ok80] >= z$lower80[ok80] & z$observado[ok80] <= z$upper80[ok80]) else NA_real_,
      cobertura95 = if (any(ok95)) mean(z$observado[ok95] >= z$lower95[ok95] & z$observado[ok95] <= z$upper95[ok95]) else NA_real_,
      ancho80 = if (any(ok80)) mean(z$upper80[ok80] - z$lower80[ok80]) else NA_real_,
      ancho95 = if (any(ok95)) mean(z$upper95[ok95] - z$lower95[ok95]) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  ans <- do.call(rbind, out)
  rownames(ans) <- NULL
  ans[do.call(order, ans[claves]), , drop = FALSE]
}

calcular_dm_hln_cuatro <- function(perdida_1, perdida_2, horizonte,
                                    indices_origen = NULL) {
  d <- as.numeric(perdida_1) - as.numeric(perdida_2)
  if (is.null(indices_origen)) indices_origen <- seq_along(d)
  indices_origen <- as.integer(indices_origen)
  if (length(indices_origen) != length(d)) {
    stop("Los indices de origen no coinciden con las diferencias de perdida.", call. = FALSE)
  }
  validos <- is.finite(d) & !is.na(indices_origen)
  d <- d[validos]
  indices_origen <- indices_origen[validos]
  orden <- order(indices_origen)
  d <- d[orden]
  indices_origen <- indices_origen[orden]
  if (anyDuplicated(indices_origen)) {
    stop("Hay origenes duplicados en la serie de diferencias DM.", call. = FALSE)
  }
  n <- length(d)
  h <- as.integer(horizonte)
  salida <- list(n = n, diferencia_media = if (n) mean(d) else NA_real_,
                 DM = NA_real_, DM_HLN = NA_real_, p_valor = NA_real_,
                 motivo = NA_character_)
  if (n <= h + 2L || h < 1L) {
    salida$motivo <- "Muestra insuficiente para DM-HLN con este horizonte."
    return(salida)
  }
  u <- d - mean(d)
  gamma0 <- sum(u^2) / n
  var_lp <- gamma0
  if (h > 1L) {
    distancias <- diff(indices_origen)
    for (k in seq_len(min(h - 1L, max(indices_origen) - min(indices_origen)))) {
      pares <- which(distancias == k)
      if (!length(pares)) next
      # No se comprimen los huecos dejados por origenes fallidos: solo se
      # usa autocovarianza entre origenes realmente separados por k dias.
      gamma_k <- sum(u[pares] * u[pares + 1L]) / n
      var_lp <- var_lp + 2 * (1 - k / h) * gamma_k
    }
  }
  if (!is.finite(var_lp) || var_lp <= 0) {
    salida$motivo <- "Varianza HAC no positiva o no finita."
    return(salida)
  }
  dm <- mean(d) / sqrt(var_lp / n)
  factor_hln <- sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n)
  if (!is.finite(factor_hln) || factor_hln <= 0) {
    salida$motivo <- "No se puede aplicar la correccion HLN con esta muestra."
    return(salida)
  }
  dm_hln <- dm * factor_hln
  salida$DM <- dm
  salida$DM_HLN <- dm_hln
  salida$p_valor <- 2 * stats::pt(abs(dm_hln), df = n - 1L, lower.tail = FALSE)
  salida$factor_HLN <- factor_hln
  salida$motivo <- ""
  salida
}

comparar_dm_cuatro <- function(pronosticos) {
  d <- filtrar_pronosticos_comunes_cuatro(pronosticos)
  pares <- utils::combn(c("SARIMAX(1,1,1)(0,0,1)[7]",
                           "SARIMAX(1,1,1)(1,0,0)[7]",
                           "ETS", "Ingenuo estacional"), 2L, simplify = FALSE)
  bloques <- unique(as.character(d$bloque))
  ventanas <- unique(as.character(d$ventana))
  hs <- sort(unique(d$horizonte))
  salida <- list()
  k_out <- 0L
  for (v in ventanas) for (b in bloques) for (h in hs) for (par in pares) {
    a <- d[d$ventana == v & d$bloque == b & d$horizonte == h & d$modelo == par[1], , drop = FALSE]
    c <- d[d$ventana == v & d$bloque == b & d$horizonte == h & d$modelo == par[2], , drop = FALSE]
    if (!nrow(a) || !nrow(c)) next
    claves <- c("id_origen", "fecha_origen", "fecha_objetivo", "horizonte")
    z <- merge(a[, c(claves, "error")], c[, c(claves, "error")],
               by = claves, suffixes = c("_1", "_2"))
    dm <- calcular_dm_hln_cuatro(z$error_1^2, z$error_2^2, h,
                                     indices_origen = z$id_origen)
    k_out <- k_out + 1L
    salida[[k_out]] <- data.frame(
      ventana = v, bloque = b, horizonte = h,
      modelo_1 = par[1], modelo_2 = par[2],
      n = dm$n, diferencia_MSE = dm$diferencia_media,
      DM = dm$DM, DM_HLN = dm$DM_HLN, p_valor = dm$p_valor,
      motivo_DM = dm$motivo,
      ganador_descriptivo = if (!is.finite(dm$diferencia_media)) NA_character_ else
        if (dm$diferencia_media < 0) par[1] else if (dm$diferencia_media > 0) par[2] else "Empate",
      stringsAsFactors = FALSE
    )
  }
  if (!length(salida)) return(data.frame())
  tabla <- do.call(rbind, salida)
  tabla$p_Holm <- NA_real_
  grupos <- split(seq_len(nrow(tabla)), interaction(tabla$ventana, tabla$bloque,
                                                   drop = TRUE))
  for (idx in grupos) tabla$p_Holm[idx] <- stats::p.adjust(tabla$p_valor[idx], method = "holm")
  tabla$significativo_5_Holm <- is.finite(tabla$p_Holm) & tabla$p_Holm < 0.05
  tabla
}

resumir_global_cuatro <- function(pronosticos) {
  d <- filtrar_pronosticos_comunes_cuatro(pronosticos)
  if (!nrow(d)) return(data.frame())
  grupos <- split(d, interaction(d$ventana, d$modelo, drop = TRUE))
  out <- lapply(grupos, function(z) {
    den <- abs(z$observado) + abs(z$pronostico)
    data.frame(
      ventana = z$ventana[1], modelo = z$modelo[1],
      n_pronosticos = nrow(z), n_origenes = length(unique(z$id_origen)),
      MAE = mean(abs(z$error)), RMSE = sqrt(mean(z$error^2)),
      MASE = mean(z$MASE_origen), sesgo = mean(z$error),
      sMAPE_pct = if (all(den == 0)) NA_real_ else mean(ifelse(den == 0, NA_real_, 200 * abs(z$error) / den), na.rm = TRUE),
      cobertura80 = { ok <- is.finite(z$lower80) & is.finite(z$upper80); if (any(ok)) mean(z$observado[ok] >= z$lower80[ok] & z$observado[ok] <= z$upper80[ok]) else NA_real_ },
      cobertura95 = { ok <- is.finite(z$lower95) & is.finite(z$upper95); if (any(ok)) mean(z$observado[ok] >= z$lower95[ok] & z$observado[ok] <= z$upper95[ok]) else NA_real_ },
      ancho80 = { ok <- is.finite(z$lower80) & is.finite(z$upper80); if (any(ok)) mean(z$upper80[ok] - z$lower80[ok]) else NA_real_ },
      ancho95 = { ok <- is.finite(z$lower95) & is.finite(z$upper95); if (any(ok)) mean(z$upper95[ok] - z$lower95[ok]) else NA_real_ },
      stringsAsFactors = FALSE
    )
  })
  ans <- do.call(rbind, out)
  rownames(ans) <- NULL
  ans[order(ans$ventana, ans$modelo), , drop = FALSE]
}

crear_firma_validacion_cuatro <- function(archivos, configuracion) {
  existentes <- archivos[file.exists(archivos)]
  hashes <- if (length(existentes)) {
    stats::setNames(unname(tools::md5sum(existentes)), basename(existentes))
  } else character()
  firma <- list(
    version = "validacion_sarimax_4_candidatos_v3_efectos_futuros_DM_ventanas",
    hashes = hashes,
    configuracion = configuracion,
    R = as.character(getRversion()),
    forecast = as.character(utils::packageVersion("forecast")),
    tsoutliers = as.character(utils::packageVersion("tsoutliers")),
    readxl = as.character(utils::packageVersion("readxl"))
  )
  tmp <- tempfile("firma_validacion_cuatro_", fileext = ".rds")
  saveRDS(firma, tmp, version = 3)
  id <- unname(tools::md5sum(tmp))
  unlink(tmp)
  list(firma = firma, id = id)
}

escribir_tabla_cuatro <- function(x, ruta) {
  utils::write.csv(x, ruta, row.names = FALSE, fileEncoding = "UTF-8", na = "")
}

crear_graficos_validacion_cuatro <- function(metricas, cobertura, carpeta_figuras,
                                              ventana = "expansiva") {
  dir.create(carpeta_figuras, recursive = TRUE, showWarnings = FALSE)
  m <- metricas[metricas$ventana == ventana, , drop = FALSE]
  c80 <- cobertura[cobertura$ventana == ventana, , drop = FALSE]
  if (!nrow(m)) {
    warning("No hay metricas para graficar en la ventana ", ventana, call. = FALSE)
    return(invisible(FALSE))
  }
  columnas_cobertura <- intersect(c("modelo", "horizonte", "cobertura80", "cobertura95"), names(c80))
  tabla_plot <- if (length(columnas_cobertura) >= 4L) {
    merge(m, c80[, columnas_cobertura, drop = FALSE],
          by = c("modelo", "horizonte"), all.x = TRUE, sort = FALSE)
  } else m
  modelos <- unique(as.character(tabla_plot$modelo))
  dibujar <- function(variable, archivo, titulo, ylab, referencia = NULL) {
    grDevices::png(file.path(carpeta_figuras, archivo), width = 1200, height = 760, res = 130)
    on.exit(grDevices::dev.off(), add = TRUE)
    if (!variable %in% names(tabla_plot)) {
      graphics::plot.new()
      graphics::title(main = paste(titulo, "(sin datos disponibles)"))
      return(invisible(NULL))
    }
    rango <- range(tabla_plot[[variable]], finite = TRUE)
    if (!all(is.finite(rango))) {
      graphics::plot.new()
      graphics::title(main = paste(titulo, "(sin datos suficientes)"))
      return(invisible(NULL))
    }
    graphics::plot(NA, xlim = range(tabla_plot$horizonte), ylim = rango,
                   xlab = "Horizonte (dias)", ylab = ylab, main = titulo)
    for (j in seq_along(modelos)) {
      z <- tabla_plot[tabla_plot$modelo == modelos[j], , drop = FALSE]
      z <- z[order(z$horizonte), , drop = FALSE]
      graphics::lines(z$horizonte, z[[variable]], type = "b", pch = 19, col = j)
    }
    if (!is.null(referencia)) graphics::abline(h = referencia, lty = 2)
    graphics::legend("topleft", legend = modelos, col = seq_along(modelos),
                     lty = 1, pch = 19, bty = "n", cex = 0.85)
  }
  dibujar("MASE", paste0("validacion_4_candidatos_MASE_", ventana, ".png"),
          paste("MASE por horizonte - ventana", ventana), "MASE")
  dibujar("RMSE", paste0("validacion_4_candidatos_RMSE_", ventana, ".png"),
          paste("RMSE por horizonte - ventana", ventana), "RMSE (incidentes)")
  dibujar("cobertura80", paste0("validacion_4_candidatos_cobertura80_", ventana, ".png"),
          paste("Cobertura de intervalos 80 % - ventana", ventana), "Cobertura empirica", 0.80)
  dibujar("cobertura95", paste0("validacion_4_candidatos_cobertura95_", ventana, ".png"),
          paste("Cobertura de intervalos 95 % - ventana", ventana), "Cobertura empirica", 0.95)
  invisible(TRUE)
}
