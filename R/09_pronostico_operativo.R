# -----------------------------------------------------------------------------
# Pronostico operativo de los modelos SARIMAX finalistas y ETS automatico.
# Reutiliza la especificacion y los pasos de entrenamiento de la validacion H5.
# Requiere cargar R/*.R y analisis/funciones_validacion_cuatro_candidatos.R.
# -----------------------------------------------------------------------------

#' Reestimar un modelo validado y pronosticar desde una fecha de corte
#'
#' @param archivo Ruta al Excel original de incidentes.
#' @param fecha_corte Ultimo dia incluido en el entrenamiento.
#' @param horizonte Numero de dias a pronosticar (1 a 30).
#' @param modelo Identificador SARIMAX_MA_estacional, SARIMAX_AR_estacional o ETS_automatico.
#' @param fecha_intervencion Fecha desde la cual la intervencion LS se conoce.
#' @param npaths_bootstrap Numero de trayectorias para el bootstrap residual (minimo 1000).
#' @param seed_bootstrap Semilla reproducible para las trayectorias bootstrap.
#' @return Lista con historial, pronosticos, lambda y metadatos del ajuste.
pronosticar_operativo <- function(
  archivo,
  fecha_corte,
  horizonte = 14L,
  modelo = "SARIMAX_AR_estacional",
  fecha_intervencion = as.Date("2020-03-21"),
  npaths_bootstrap = 5000L,
  seed_bootstrap = 20261210L
) {
  paquetes <- c("readxl", "forecast", "tsoutliers")
  faltantes <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
  if (length(faltantes)) {
    stop("Instale los paquetes requeridos: ", paste(faltantes, collapse = ", "),
         call. = FALSE)
  }
  # Recuperar las dependencias de validacion desde la raiz del proyecto si
  # el usuario invoca esta funcion fuera del QMD o en una sesion nueva.
  raiz_operativo <- getOption("st5.raiz_proyecto", NULL)
  if (is.null(raiz_operativo) || !dir.exists(raiz_operativo)) {
    raiz_operativo <- normalizePath(
      file.path(dirname(archivo), ".."), winslash = "/", mustWork = FALSE
    )
  }
  archivo_validacion <- file.path(
    raiz_operativo, "analisis", "funciones_validacion_cuatro_candidatos.R"
  )
  funciones_necesarias <- c(
    "especificaciones_sarimax_validacion",
    "pronosticar_sarimax_candidato_origen",
    "con_semilla_bootstrap_cuatro"
  )
  faltan_funciones <- funciones_necesarias[!vapply(funciones_necesarias, function(nm) {
    is.function(get0(nm, envir = .GlobalEnv, inherits = FALSE))
  }, logical(1))]
  if (length(faltan_funciones) && file.exists(archivo_validacion)) {
    sys.source(archivo_validacion, envir = .GlobalEnv)
    faltan_funciones <- funciones_necesarias[!vapply(funciones_necesarias, function(nm) {
      is.function(get0(nm, envir = .GlobalEnv, inherits = FALSE))
    }, logical(1))]
  }
  if (length(faltan_funciones)) {
    stop(
      paste0(
        "No se pudieron cargar las dependencias del pronostico operativo. Archivo revisado: ",
        normalizePath(archivo_validacion, winslash = "/", mustWork = FALSE),
        ". Funciones ausentes: ", paste(faltan_funciones, collapse = ", "),
        ". Confirme que el archivo exista en la carpeta analisis/ del mismo repositorio " ,
        "que contiene el archivo de datos."
      ),
      call. = FALSE
    )
  }

  fecha_corte <- as.Date(fecha_corte)
  horizonte <- as.integer(horizonte)
  fecha_intervencion <- as.Date(fecha_intervencion)
  if (length(fecha_corte) != 1L || is.na(fecha_corte)) {
    stop("'fecha_corte' debe ser una fecha válida.", call. = FALSE)
  }
  if (length(horizonte) != 1L || is.na(horizonte) ||
      horizonte < 1L || horizonte > 30L) {
    stop("'horizonte' debe ser un entero entre 1 y 30 días.", call. = FALSE)
  }
  npaths_bootstrap <- as.integer(npaths_bootstrap)
  seed_bootstrap <- as.integer(seed_bootstrap)
  if (length(npaths_bootstrap) != 1L || is.na(npaths_bootstrap) || npaths_bootstrap < 1000L) {
    stop("'npaths_bootstrap' debe ser un entero de al menos 1000 trayectorias.", call. = FALSE)
  }
  if (length(seed_bootstrap) != 1L || is.na(seed_bootstrap)) {
    stop("'seed_bootstrap' debe ser un entero válido.", call. = FALSE)
  }

  datos <- leer_serie(archivo, frecuencia = 7L)
  fechas_disponibles <- as.Date(datos$fechas)
  conteos_disponibles <- as.numeric(datos$conteos)
  if (fecha_corte < min(fechas_disponibles) + 729L) {
    stop("La fecha de corte deja menos de 730 observaciones de entrenamiento.",
         call. = FALSE)
  }
  if (fecha_corte > max(fechas_disponibles)) {
    stop(paste0(
      "La fecha de corte supera el último dato disponible (",
      format(max(fechas_disponibles), "%Y-%m-%d"), "). Actualice primero el archivo de datos."
    ), call. = FALSE)
  }

  indices_train <- which(fechas_disponibles <= fecha_corte)
  fechas_train <- fechas_disponibles[indices_train]
  conteos_train <- conteos_disponibles[indices_train]
  n_train <- length(conteos_train)
  if (n_train < 730L || any(!is.finite(conteos_train)) || any(conteos_train <= 0)) {
    stop("El entrenamiento debe contener al menos 730 conteos positivos y finitos.",
         call. = FALSE)
  }

  # Las decisiones del perfil y los once regresores son las mismas que en H5.
  config_env <- new.env(parent = environment())
  ruta_config <- file.path(dirname(archivo), "..", "config", "decisiones_validacion_sarimax.R")
  if (!file.exists(ruta_config)) {
    # Si el archivo de datos no está en datos/, se permite indicar la config
    # desde la raíz mediante la opción del proyecto.
    raiz <- getOption("st5.raiz_proyecto", getwd())
    ruta_config <- file.path(raiz, "config", "decisiones_validacion_sarimax.R")
  }
  if (!file.exists(ruta_config)) {
    stop("No se encontró config/decisiones_validacion_sarimax.R.", call. = FALSE)
  }
  sys.source(ruta_config, envir = config_env)
  cfg <- config_env$decisiones_validacion_sarimax
  perfil_cfg <- cfg$boxcox_perfil

  perfil <- perfil_lambda(
    serie = stats::ts(conteos_train, frequency = as.integer(cfg$periodo)),
    fechas = fechas_train,
    fecha_intervencion = fecha_intervencion,
    periodo = as.integer(cfg$periodo),
    p_aux = as.integer(perfil_cfg$p_aux),
    p_sens = as.integer(perfil_cfg$p_sens),
    lambda_limites = as.numeric(perfil_cfg$lambda_limites),
    paso_lambda = as.numeric(perfil_cfg$paso_lambda)
  )
  lambda_train <- as.numeric(perfil$lambda_usado)
  if (length(lambda_train) != 1L || !is.finite(lambda_train)) {
    stop("El perfil Box-Cox no devolvió un lambda finito.", call. = FALSE)
  }

  fechas_futuras <- seq(max(fechas_train) + 1L, by = "day", length.out = horizonte)
  fechas_modelo <- c(fechas_train, fechas_futuras)
  calendario <- crear_calendario_colombia(fechas_modelo)
  xreg_completo <- crear_xreg_calendario(calendario)
  exogenas <- as.character(cfg$exogenas)
  if (!all(exogenas %in% colnames(xreg_completo))) {
    stop("El calendario no contiene los once regresores especificados para H5.",
         call. = FALSE)
  }
  xreg <- xreg_completo[, exogenas, drop = FALSE]
  storage.mode(xreg) <- "double"

  indices_futuros <- n_train + seq_len(horizonte)
  conteos_ext <- c(conteos_train, rep(NA_real_, horizonte))

  if (identical(modelo, "ETS_automatico")) {
    # ETS es un referente univariado en H5: no utiliza regresores de calendario
    # ni el procedimiento Chen-Liu aplicado a los SARIMAX.
    ajuste_ets <- forecast::ets(
      stats::ts(conteos_train, frequency = as.integer(cfg$periodo)),
      model = "ZZZ", lambda = lambda_train, biasadj = TRUE
    )
    fc_ets <- forecast::forecast(
      ajuste_ets, h = horizonte, level = c(80, 95), biasadj = TRUE
    )
    fc_ets_boot <- con_semilla_bootstrap_cuatro(
      seed_bootstrap,
      forecast::forecast(
        ajuste_ets, h = horizonte, level = c(80, 95),
        simulate = TRUE, bootstrap = TRUE, npaths = npaths_bootstrap,
        biasadj = TRUE
      )
    )
    media <- as.numeric(fc_ets$mean)
    lower <- as.matrix(fc_ets$lower)
    upper <- as.matrix(fc_ets$upper)
    lower_boot <- as.matrix(fc_ets_boot$lower)
    upper_boot <- as.matrix(fc_ets_boot$upper)
    if (!all(c("80%", "95%") %in% colnames(lower)) ||
        !all(c("80%", "95%") %in% colnames(upper)) ||
        !all(c("80%", "95%") %in% colnames(lower_boot)) ||
        !all(c("80%", "95%") %in% colnames(upper_boot))) {
      stop("ETS no devolvió todos los intervalos analíticos y bootstrap del 80 % y 95 %.", call. = FALSE)
    }
    pr <- list(
      media = media,
      lower80 = lower[, "80%"], upper80 = upper[, "80%"],
      lower95 = lower[, "95%"], upper95 = upper[, "95%"]
    )
    pr_bootstrap <- list(
      lower80 = lower_boot[, "80%"], upper80 = upper_boot[, "80%"],
      lower95 = lower_boot[, "95%"], upper95 = upper_boot[, "95%"]
    )
    nombre_modelo <- paste0("ETS automático (", ajuste_ets$method, ")")
    n_atipicos <- 0L
    estado_tso <- "No aplica: ETS univariado"
    intervencion_incluida <- FALSE
    n_regresores <- 0L
    sigma <- as.numeric(ajuste_ets$sigma)
    eventos <- data.frame()
  } else {
    especificaciones <- especificaciones_sarimax_validacion()
    coincidencia <- which(vapply(especificaciones, function(z) identical(z$id, modelo), logical(1)))
    if (length(coincidencia) != 1L) {
      stop("Seleccione SARIMAX-AR estacional, SARIMAX-MA estacional o ETS automático.",
           call. = FALSE)
    }
    spec <- especificaciones[[coincidencia]]
    ajuste <- pronosticar_sarimax_candidato_origen(
      spec = spec,
      conteos = conteos_ext,
      fechas = fechas_modelo,
      indices_train = seq_len(n_train),
      indices_future = indices_futuros,
      xreg_calendario = xreg,
      fecha_intervencion = fecha_intervencion,
      lambda = lambda_train,
      umbral_atipicos = 3.5,
      delta_TC = 0.7,
      maxit_atipicos = 1L,
      maxit_iloop = 4L,
      maxit_oloop = 4L,
      periodo = as.integer(cfg$periodo),
      bootstrap_npaths = npaths_bootstrap,
      bootstrap_seed = seed_bootstrap
    )
    pr <- ajuste$pronostico
    pr_bootstrap <- ajuste$pronostico_bootstrap
    nombre_modelo <- spec$modelo
    n_atipicos <- ajuste$n_atipicos
    estado_tso <- ajuste$estado_tso
    intervencion_incluida <- ajuste$intervencion_incluida
    n_regresores <- ajuste$n_regresores
    sigma <- ajuste$sigma
    eventos <- ajuste$eventos
  }

  pronosticos <- data.frame(
    fecha = fechas_futuras,
    pronostico = as.numeric(pr$media),
    inferior80 = as.numeric(pr$lower80),
    superior80 = as.numeric(pr$upper80),
    inferior95 = as.numeric(pr$lower95),
    superior95 = as.numeric(pr$upper95),
    inferior80_bootstrap = as.numeric(pr_bootstrap$lower80),
    superior80_bootstrap = as.numeric(pr_bootstrap$upper80),
    inferior95_bootstrap = as.numeric(pr_bootstrap$lower95),
    superior95_bootstrap = as.numeric(pr_bootstrap$upper95),
    stringsAsFactors = FALSE
  )
  if (any(!is.finite(as.matrix(pronosticos[, -1, drop = FALSE])))) {
    stop("El pronóstico o alguno de sus intervalos analíticos/bootstrap no es finito.", call. = FALSE)
  }
  pares_intervalos <- list(
    c("inferior80", "superior80"),
    c("inferior95", "superior95"),
    c("inferior80_bootstrap", "superior80_bootstrap"),
    c("inferior95_bootstrap", "superior95_bootstrap")
  )
  if (any(vapply(pares_intervalos, function(par) {
    any(pronosticos[[par[1]]] > pronosticos[[par[2]]])
  }, logical(1)))) {
    stop("Se obtuvo al menos un intervalo con límite inferior mayor que el superior.", call. = FALSE)
  }

  list(
    historico = data.frame(fecha = fechas_train, observado = conteos_train),
    pronosticos = pronosticos,
    resumen = list(
      modelo = nombre_modelo,
      fecha_corte = max(fechas_train),
      primer_dia_entrenamiento = min(fechas_train),
      n_entrenamiento = n_train,
      horizonte = horizonte,
      lambda = lambda_train,
      n_atipicos = n_atipicos,
      estado_tso = estado_tso,
      intervencion_LS_incluida = intervencion_incluida,
      n_regresores = n_regresores,
      n_regresores_calendario = if (identical(modelo, "ETS_automatico")) 0L else length(exogenas),
      n_variables_exogenas = if (identical(modelo, "ETS_automatico")) 0L else n_regresores,
      sigma = sigma,
      npaths_bootstrap = npaths_bootstrap,
      seed_bootstrap = seed_bootstrap,
      metodo_bootstrap = "Remuestreo de innovaciones residuales, condicionado al ajuste estimado",
      ultimo_dato_disponible = max(fechas_disponibles)
    ),
    perfil_boxcox = perfil,
    eventos_atipicos = eventos
  )
}

# Alias de compatibilidad para scripts anteriores que consultaban solo SARIMAX.
pronosticar_operativo_sarimax <- pronosticar_operativo
