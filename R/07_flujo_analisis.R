# -----------------------------------------------------------------------------
# 07_flujo_analisis.R
# Flujo secuencial con decisiones trazables y pausa para elegir el modelo final.
# -----------------------------------------------------------------------------

#' Ejecutar una etapa y reportar su duracion en consola.
medir_etapa <- function(nombre, codigo) {
  inicio <- Sys.time()
  message("\n[", format(inicio, "%H:%M:%S"), "] ", nombre, "...")
  resultado <- tryCatch(
    eval(substitute(codigo), envir = parent.frame()),
    error = function(e) {
      transcurrido <- as.numeric(difftime(Sys.time(), inicio, units = "mins"))
      message("[", format(Sys.time(), "%H:%M:%S"), "] ERROR en ", nombre,
              " despues de ", format(round(transcurrido, 2), nsmall = 2),
              " minutos: ", conditionMessage(e))
      stop(e)
    }
  )
  transcurrido <- as.numeric(difftime(Sys.time(), inicio, units = "mins"))
  message("[", format(Sys.time(), "%H:%M:%S"), "] Completado: ", nombre,
          " (", format(round(transcurrido, 2), nsmall = 2), " min).")
  resultado
}

#' Validar y normalizar decisiones opcionales del usuario
#' @param decisiones Lista definida en config/decisiones_analisis.R.
#' @return Lista normalizada.
normalizar_decisiones <- function(decisiones = list()) {
  if (is.null(decisiones)) decisiones <- list()
  if (!is.list(decisiones)) stop("'decisiones' debe ser una lista.", call. = FALSE)
  defaults <- list(
    pares_eacf = NULL,
    pares_eacf_por_D = list(),
    usar_respaldo_eacf = TRUE,
    d_final = NULL,
    D_final = NULL,
    intervencion = NULL,
    incluir_constante = NULL,
    modelo_final = NULL,
    ejecutar_tso = FALSE,
    umbral_atipicos = 3.5,
    delta_TC = 0.7,
    maxit_atipicos = 1L,
    maxit_iloop = 4L,
    maxit_oloop = 4L
  )
  defaults[names(decisiones)] <- decisiones
  decisiones <- defaults
  if (!is.list(decisiones$pares_eacf_por_D)) {
    stop("'pares_eacf_por_D' debe ser una lista con nombres D0 y/o D1.",
         call. = FALSE)
  }
  nombres_override <- names(decisiones$pares_eacf_por_D)
  if (length(decisiones$pares_eacf_por_D) &&
      (is.null(nombres_override) || any(!nombres_override %in% c("D0", "D1")))) {
    stop("'pares_eacf_por_D' solo admite los nombres D0 y D1.", call. = FALSE)
  }
  if (!is.logical(decisiones$usar_respaldo_eacf) ||
      length(decisiones$usar_respaldo_eacf) != 1L || is.na(decisiones$usar_respaldo_eacf)) {
    stop("'usar_respaldo_eacf' debe ser TRUE o FALSE.", call. = FALSE)
  }
  if (!is.logical(decisiones$ejecutar_tso) ||
      length(decisiones$ejecutar_tso) != 1L || is.na(decisiones$ejecutar_tso)) {
    stop("'ejecutar_tso' debe ser TRUE o FALSE.", call. = FALSE)
  }

  validar_diferencia <- function(x, maximo, nombre) {
    if (is.null(x)) return(NULL)
    if (length(x) != 1L || is.na(x) || !is.finite(x) ||
        x < 0L || x > maximo || x != as.integer(x)) {
      stop("La decision ", nombre, " debe ser un entero entre 0 y ", maximo, ".",
           call. = FALSE)
    }
    as.integer(x)
  }
  decisiones$d_final <- validar_diferencia(decisiones$d_final, 2L, "d_final")
  decisiones$D_final <- validar_diferencia(decisiones$D_final, 1L, "D_final")
  if (!is.null(decisiones$D_final)) {
    stop("D_final ya no se fija manualmente: el flujo identifica siempre las ramas D=0 y D=1.",
         call. = FALSE)
  }
  if (!is.null(decisiones$incluir_constante) &&
      (length(decisiones$incluir_constante) != 1L ||
       is.na(decisiones$incluir_constante) ||
       !is.logical(decisiones$incluir_constante))) {
    stop("'incluir_constante' debe ser TRUE, FALSE o NULL.", call. = FALSE)
  }
  if (!is.null(decisiones$intervencion)) {
    stop(paste0(
      "La seleccion de intervenciones queda fuera de las etapas 0-3. ",
      "Primero se debe documentar la fuente y definir los regresores en la etapa correspondiente."
    ), call. = FALSE)
  }
  if (!is.null(decisiones$modelo_final)) {
    stop(paste0(
      "No se permite fijar modelo_final en la configuracion. ",
      "El unico SARIMA se selecciona desde analisis/revisar_modelos.R."
    ), call. = FALSE)
  }
  decisiones
}

#' Combinar las comparaciones AIC/BIC de las ramas D=0 y D=1
#'
#' Los criterios se conservan dentro de cada rama; no se ordenan globalmente
#' entre órdenes de diferenciación distintos.
combinar_comparaciones_por_D <- function(comparaciones) {
  requeridas <- c("D0", "D1")
  if (!all(requeridas %in% names(comparaciones))) {
    stop("Se requieren comparaciones independientes para D=0 y D=1.", call. = FALSE)
  }
  tablas <- list()
  candidatos <- list()
  finalistas <- list()
  ajustes_ml <- list()
  for (rama in requeridas) {
    cmp <- comparaciones[[rama]]
    tb <- cmp$tabla
    tb$rama_D <- rama
    tablas[[rama]] <- tb
    ca <- cmp$candidatos
    ca$d <- 0L
    ca$D <- as.integer(sub("D", "", rama))
    ca$rama_D <- rama
    candidatos[[rama]] <- ca
    fi <- cmp$finalistas
    fi$D <- as.integer(sub("D", "", rama))
    fi$rama_D <- rama
    finalistas[[rama]] <- fi
    for (nombre in names(cmp$ajustes_ml)) {
      ajustes_ml[[nombre]] <- cmp$ajustes_ml[[nombre]]
    }
  }
  tabla <- do.call(rbind, tablas)
  tabla <- tabla[order(tabla$D, tabla$BIC, tabla$AIC), , drop = FALSE]
  rownames(tabla) <- NULL
  candidaturas <- do.call(rbind, candidatos)
  rownames(candidaturas) <- NULL
  finalistas_tabla <- do.call(rbind, finalistas)
  rownames(finalistas_tabla) <- NULL
  list(
    tabla = tabla,
    candidatos = candidaturas,
    finalistas = finalistas_tabla,
    ajustes_ml = ajustes_ml,
    por_D = comparaciones,
    protocolo = list(
      ramas = c("D=0", "D=1"),
      comparacion_criterios = "AIC/BIC se ordenan dentro de cada D; no se comparan directamente entre D distintos",
      numero_candidatos = nrow(tabla),
      numero_D0 = nrow(comparaciones$D0$tabla),
      numero_D1 = nrow(comparaciones$D1$tabla)
    ),
    mejor_modelo_BIC = NA_character_,
    mejor_modelo_AIC = NA_character_
  )
}

#' Recuperar un ajuste ML utilizable como referencia de una comparacion
obtener_referencia_ml <- function(comparacion) {
  nombres <- names(comparacion$ajustes_ml)
  validos <- nombres[vapply(comparacion$ajustes_ml, function(x) {
    !is.null(x) && !inherits(x, "error")
  }, logical(1))]
  if (!length(validos)) return(NULL)
  preferido <- comparacion$mejor_modelo_BIC
  if (length(preferido) == 1L && preferido %in% validos) {
    return(comparacion$ajustes_ml[[preferido]])
  }
  comparacion$ajustes_ml[[validos[1L]]]
}

#' Nombre del ajuste ML utilizable elegido como referencia provisional
obtener_nombre_referencia_ml <- function(comparacion) {
  nombres <- names(comparacion$ajustes_ml)
  validos <- nombres[vapply(comparacion$ajustes_ml, function(x) {
    !is.null(x) && !inherits(x, "error")
  }, logical(1))]
  if (!length(validos)) return(NULL)
  preferido <- comparacion$mejor_modelo_BIC
  if (length(preferido) == 1L && !is.na(preferido) && preferido %in% validos) {
    return(preferido)
  }
  validos[1L]
}

#' Preparar el analisis con dos ramas D y diagnosticar hasta cuatro candidatos iniciales
#'
#' La primera deteccion de atipicos usa un modelo provisional derivado de EACF.
#' Despues se corrige la serie, se documenta integracion y se identifican ramas
#' independientes D=0 y D=1. La seleccion posterior presenta candidatos por
#' tandas para que el analista apruebe un unico SARIMA.
#'
#' @param archivo Ruta del archivo original.
#' @param fecha_corte Fecha maxima incluida o NULL.
#' @param fecha_intervencion Fecha de referencia de la intervencion LS documentada para 2020-03-21.
#' @param frecuencia Periodo estacional de la serie.
#' @param decisiones Lista de decisiones/ajustes manuales.
#' @return Objeto intermedio con candidatos y diagnosticos, sin modelo final.
calcular_analisis <- function(archivo,
                              fecha_corte = NULL,
                              fecha_intervencion = as.Date("2020-03-21"),
                              frecuencia = 7,
                              decisiones = list()) {
  decisiones <- normalizar_decisiones(decisiones)
  datos <- medir_etapa("1/11 Lectura y preparacion de datos",
    leer_serie(archivo, fecha_corte = fecha_corte, frecuencia = frecuencia)
  )
  calendario_colombia <- medir_etapa("2/11 Construccion del calendario colombiano",
    crear_calendario_colombia(datos$fechas)
  )
  xreg_calendario <- crear_xreg_calendario(calendario_colombia)
  prueba_dias_semana <- prueba_f_dias_semana(datos$conteos, xreg_calendario)
  datos$calendario_colombia <- calendario_colombia
  datos$xreg_calendario <- xreg_calendario
  indice_pre <- which(datos$fechas < as.Date(fecha_intervencion))
  if (length(indice_pre) < 100L) {
    stop("No hay suficientes observaciones para continuar el analisis.",
         call. = FALSE)
  }

  # 1. Transformacion inicial de la serie segun la regla configurada.
  boxcox <- medir_etapa("3/11 Transformacion Box-Cox",
    perfil_lambda(datos$serie, datos$fechas,
                  fecha_intervencion = fecha_intervencion,
                  periodo = frecuencia)
  )
  serie_bc <- boxcox_tr(datos$serie, boxcox$lambda_usado)
  serie_bc_pre <- stats::ts(as.numeric(serie_bc)[indice_pre], frequency = frecuencia)

  # 2. Integracion inicial con ADF/HEGY y ACF/PACF de la serie de trabajo.
  # La decision acordada fija d=0. Para el ajuste provisional se usa D=0;
  # la especificacion final evaluara por separado D=0 y D=1.
  integracion_pre <- medir_etapa("4/11 Integracion inicial: HEGY, ADF y ACF/PACF",
    evaluar_integracion(serie_bc_pre, periodo = frecuencia)
  )
  d_pre <- 0L
  D_pre <- 0L
  integracion_pre$d_adoptado <- 0L
  integracion_pre$D_usado_solo_para_preajuste <- 0L
  integracion_pre$nota_adopcion <- "d=0 se conserva para la reconstruccion; el preajuste usa D=0 y la seleccion final evalua D=0 y D=1"
  serie_pre_estacionaria <- aplicar_diferencias(
    serie_bc_pre, d = d_pre, D = D_pre, periodo = frecuencia
  )
  columnas_dia <- grep("^dia_", colnames(xreg_calendario), value = TRUE)
  xreg_dias_completo <- xreg_calendario[, columnas_dia, drop = FALSE]
  xreg_dias_pre <- xreg_dias_completo[indice_pre, , drop = FALSE]
  ajuste_dias_pre <- retirar_media_deterministica_semanal(
    serie_bc_pre, xreg_dias_pre
  )

  # 3. Antes de aplicar la EACF se retira la media semanal deterministica.
  # Los regresores de dia se incluyen tambien en el modelo provisional de TSO
  # para no clasificar sistematicamente como atipicos los dias de mayor riesgo.
  identificacion_pre <- medir_etapa("5/11 Identificacion preliminar por EACF sin media semanal",
    identificar_serie(ajuste_dias_pre$residuos, lag_max = 4 * frecuencia,
                      ar_max = 6, ma_max = 6)
  )
  candidatos_pre <- construir_candidatos_eacf(
    identificacion_pre, ajuste_dias_pre$residuos, periodo = frecuencia,
    pares_eacf_override = decisiones$pares_eacf,
    serie_acf_pacf = serie_pre_estacionaria,
    usar_criterio_respaldo = decisiones$usar_respaldo_eacf
  )
  comparacion_pre_sin_constante <- medir_etapa("6a/11 Comparacion provisional sin media/deriva adicional",
    comparar_modelos(
      serie = serie_bc_pre, d = d_pre, D = D_pre,
      periodo = frecuencia, xreg = xreg_dias_pre,
      candidatos = candidatos_pre$candidatos,
      mostrar_progreso = TRUE, cada = 8L, criterios_ml = "BIC"
    )
  )
  decision_constante_pre <- decidir_constante(
    serie = serie_bc_pre, d = d_pre, D = D_pre, periodo = frecuencia,
    serie_modelo = serie_bc_pre,
    modelo_referencia = obtener_referencia_ml(comparacion_pre_sin_constante),
    xreg_modelo = xreg_dias_pre,
    manual = decisiones$incluir_constante
  )
  xreg_base_pre <- crear_xreg_constante(
    n = length(serie_bc_pre), d = d_pre, D = D_pre,
    incluir = decision_constante_pre$incluir
  )
  xreg_base_pre_completo <- crear_xreg_constante(
    n = length(serie_bc), d = d_pre, D = D_pre,
    incluir = decision_constante_pre$incluir
  )
  xreg_pre_total <- combinar_xreg(xreg_dias_pre, xreg_base_pre)
  xreg_pre_total_completo <- combinar_xreg(xreg_dias_completo,
                                            xreg_base_pre_completo)
  comparacion_pre <- if (!isTRUE(decision_constante_pre$incluir)) {
    comparacion_pre_sin_constante
  } else medir_etapa("6b/11 Reestimacion provisional con constante/deriva",
    comparar_modelos(
      serie = serie_bc_pre, d = d_pre, D = D_pre,
      periodo = frecuencia, xreg = xreg_pre_total,
      candidatos = candidatos_pre$candidatos,
      mostrar_progreso = TRUE, cada = 8L, criterios_ml = "BIC"
    )
  )
  nombre_provisional <- obtener_nombre_referencia_ml(comparacion_pre)
  modelo_provisional <- obtener_referencia_ml(comparacion_pre)
  if (is.null(modelo_provisional) || is.null(nombre_provisional)) {
    stop(paste0(
      "Ningun candidato provisional EACF pudo estimarse por ML. ",
      "Revise los pares EACF y los errores guardados antes de continuar."
    ), call. = FALSE)
  }
  orden_ml <- as.integer(forecast::arimaorder(modelo_provisional))
  orden_provisional <- c(orden_ml[1], d_pre, orden_ml[3],
                         orden_ml[4], D_pre, orden_ml[6])

  # 4. Registrar la intervencion LS conocida para las etapas SARIMAX.
  # Su efecto no se estima ni se resta en esta fase de identificacion inicial.
  intervencion <- list(
    tabla = data.frame(
      intervencion = "Cuarentena por la Vida (Medellin y Antioquia)",
      forma = "Cambio de nivel (LS); efecto estimado en SARIMAX",
      delta = NA_real_, parametros_adicionales = 0L, AICc = NA_real_,
      stringsAsFactors = FALSE
    ),
    modelos = list(), regresores = list(), regresores_evento = list(),
    # Se mantiene separada la matriz de regresores del flujo inicial.
    xreg = xreg_pre_total_completo, xreg_evento = NULL,
    xreg_preliminar = xreg_pre_total_completo,
    xreg_base_pre = xreg_pre_total_completo,
    xreg_base_final = NULL,
    tipo_elegido = "LS",
    origen_seleccion = paste0(
      "Intervencion contextual documentada: inicio de la Cuarentena por la Vida ",
      "en Medellin y Antioquia; fecha de efecto 2020-03-21. Su magnitud se ",
      "estima en los modelos SARIMAX posteriores."
    ),
    beta = NA_real_, error_estandar = NA_real_, delta = NA_real_,
    efecto = rep(0, length(serie_bc)),
    serie_ajustada = serie_bc,
    fechas = datos$fechas,
    fecha_intervencion = as.Date(fecha_intervencion), retardo = NA_integer_
  )

  # 5. Chen-Liu preliminar: configurable. Mientras ejecutar_tso=FALSE,
  # se conserva la serie sin ajustes y se registra explicitamente la omision.
  raiz_proyecto <- dirname(dirname(normalizePath(archivo, winslash = "/",
                                                   mustWork = TRUE)))
  archivo_log_pre <- file.path(raiz_proyecto, "salidas",
                               "registro_atipicos_preliminares.log")
  atipicos_preliminares <- medir_etapa("7/11 Deteccion preliminar con orden fijo",
    detectar_atipicos(
      modelo_provisional, serie = serie_bc, fechas = datos$fechas,
      xreg_intervencion = xreg_pre_total_completo,
      periodo = frecuencia,
      delta = decisiones$delta_TC,
      umbral = decisiones$umbral_atipicos,
      maxit = decisiones$maxit_atipicos,
      maxit.iloop = decisiones$maxit_iloop,
      maxit.oloop = decisiones$maxit_oloop,
      logfile = archivo_log_pre,
      ejecutar = decisiones$ejecutar_tso
    )
  )

  # 6. No se resta una respuesta de intervencion no documentada. Si Chen-Liu
  # esta omitido, la serie permanece sin ajustes automaticos.
  serie_limpia_ruido <- stats::ts(
    as.numeric(atipicos_preliminares$serie_ajustada),
    frequency = frecuencia,
    start = stats::start(serie_bc)
  )
  integracion_final <- medir_etapa("8/11 Reevaluacion de integracion: ADF, HEGY y ACF/PACF",
    evaluar_integracion(serie_limpia_ruido, periodo = frecuencia)
  )

  # La evidencia previa y las pruebas regulares respaldan d=0. Se conserva esa
  # decisión y se estudian ambas alternativas estacionales, sin que HEGY por
  # sí sola descarte D=1 ni la ACF imponga automáticamente esa diferencia.
  d <- if (is.null(decisiones$d_final)) 0L else as.integer(decisiones$d_final)
  integracion_final$d_adoptado <- 0L
  integracion_final$D_adoptado <- NA_integer_
  integracion_final$D_alternativas_estimadas <- c(0L, 1L)
  integracion_final$nota_adopcion <- "d=0; se estiman dos ramas estacionales independientes D=0 y D=1, sin adoptar D antes de la revision interactiva"
  if (d != 0L) {
    stop("La reconstruccion acordada mantiene d=0; no se admite d distinto de cero en esta etapa.",
         call. = FALSE)
  }
  D_opciones <- c(0L, 1L)
  ramas <- c("D0", "D1")
  series_estacionarias <- stats::setNames(vector("list", 2L), ramas)
  series_identificacion <- stats::setNames(vector("list", 2L), ramas)
  ajustes_dia_semana <- stats::setNames(vector("list", 2L), ramas)
  identificaciones <- stats::setNames(vector("list", 2L), ramas)
  candidatos_por_D <- stats::setNames(vector("list", 2L), ramas)
  comparaciones_sin_constante <- stats::setNames(vector("list", 2L), ramas)
  decisiones_constante <- stats::setNames(vector("list", 2L), ramas)
  xreg_por_D <- stats::setNames(vector("list", 2L), ramas)
  comparaciones_por_D <- stats::setNames(vector("list", 2L), ramas)

  for (i in seq_along(D_opciones)) {
    D_i <- D_opciones[i]
    rama <- ramas[i]
    message("\nIdentificacion independiente para d=0, D=", D_i, ".")
    series_estacionarias[[rama]] <- aplicar_diferencias(
      serie_limpia_ruido, d = d, D = D_i, periodo = frecuencia
    )
    # Para D=0 se elimina la media fija por dia de semana antes de la EACF;
    # la rejilla P/Q se restringe con la ACF/PACF de la serie D=0 original.
    # Para D=1 la diferencia estacional ya elimina ese patron deterministico.
    if (D_i == 0L) {
      ajustes_dia_semana[[rama]] <- retirar_media_deterministica_semanal(
        serie_limpia_ruido, xreg_dias_completo
      )
      series_identificacion[[rama]] <- ajustes_dia_semana[[rama]]$residuos
    } else {
      series_identificacion[[rama]] <- series_estacionarias[[rama]]
    }
    identificaciones[[rama]] <- medir_etapa(
      paste0("9/11 EACF para D=", D_i, " y ACF/PACF estacional"),
      identificar_serie(series_identificacion[[rama]], lag_max = 4 * frecuencia,
                         ar_max = 6, ma_max = 6)
    )
    # El override por rama tiene prioridad. Si no existe, se conserva el
    # override global heredado; NULL aplica EACF estricta y, si no hay
    # vertices admisibles, el criterio de respaldo automatico configurable.
    override_rama <- if (rama %in% names(decisiones$pares_eacf_por_D)) {
      decisiones$pares_eacf_por_D[[rama]]
    } else NULL
    if (is.null(override_rama)) override_rama <- decisiones$pares_eacf
    candidatos_por_D[[rama]] <- construir_candidatos_eacf(
      identificaciones[[rama]], series_identificacion[[rama]],
      periodo = frecuencia,
      pares_eacf_override = override_rama,
      ventana_filas = 4L, ventana_columnas = 6L,
      max_x = 1L, numero_pares = 2L,
      serie_acf_pacf = series_estacionarias[[rama]],
      usar_criterio_respaldo = decisiones$usar_respaldo_eacf
    )

    comparaciones_sin_constante[[rama]] <- medir_etapa(
      paste0("10/11 Comparacion CSS inicial sin constante, D=", D_i),
      comparar_modelos(
        serie = atipicos_preliminares$serie_ajustada,
        d = d, D = D_i, periodo = frecuencia,
        xreg = intervencion$xreg_evento,
        candidatos = candidatos_por_D[[rama]]$candidatos,
        mostrar_progreso = TRUE, cada = 8L,
        criterios_ml = c("BIC", "AIC"),
        parametros_adicionales = as.integer(grepl("^Gradual", intervencion$tipo_elegido))
      )
    )

    decisiones_constante[[rama]] <- decidir_constante(
      serie = serie_limpia_ruido, d = d, D = D_i, periodo = frecuencia,
      serie_modelo = atipicos_preliminares$serie_ajustada,
      modelo_referencia = obtener_referencia_ml(comparaciones_sin_constante[[rama]]),
      xreg_modelo = intervencion$xreg_evento,
      manual = decisiones$incluir_constante
    )
    xreg_base_i <- crear_xreg_constante(
      n = length(serie_bc), d = d, D = D_i,
      incluir = decisiones_constante[[rama]]$incluir
    )
    xreg_total_i <- combinar_xreg(xreg_base_i, intervencion$xreg_evento)
    xreg_por_D[[rama]] <- list(
      xreg = xreg_total_i,
      xreg_constante = xreg_base_i,
      xreg_intervencion = intervencion$xreg_evento,
      decision_constante = decisiones_constante[[rama]]
    )

    comparaciones_por_D[[rama]] <- if (is.null(xreg_base_i)) {
      comparaciones_sin_constante[[rama]]
    } else medir_etapa(
      paste0("10/11 Reestimacion CSS/ML con componente deterministico, D=", D_i),
      comparar_modelos(
        serie = atipicos_preliminares$serie_ajustada,
        d = d, D = D_i, periodo = frecuencia,
        xreg = xreg_total_i,
        candidatos = candidatos_por_D[[rama]]$candidatos,
        mostrar_progreso = TRUE, cada = 8L,
        criterios_ml = c("BIC", "AIC"),
        parametros_adicionales = as.integer(grepl("^Gradual", intervencion$tipo_elegido))
      )
    )
  }

  comparacion <- combinar_comparaciones_por_D(comparaciones_por_D)
  # Compatibilidad temporal con utilidades/figuras que esperan una serie única:
  # la referencia gráfica es D=0; las dos ramas quedan guardadas por separado.
  identificacion <- identificaciones$D0
  candidatos <- candidatos_por_D$D0
  serie_estacionaria_limpia <- series_estacionarias$D0
  decision_constante_final <- decisiones_constante$D0
  xreg_final <- xreg_por_D$D0$xreg
  intervencion$xreg_base_final <- xreg_por_D$D0$xreg_constante

  diagnosticos_finalistas <- medir_etapa(
    "11/11 Diagnostico ML de los cuatro candidatos iniciales",
    lapply(comparacion$finalistas$modelo, function(nombre) {
      ajuste <- comparacion$ajustes_ml[[nombre]]
      if (is.null(ajuste) || inherits(ajuste, "error")) return(NULL)
      tryCatch(diagnosticar_modelo(ajuste, periodo = frecuencia),
               error = function(e) NULL)
    })
  )
  names(diagnosticos_finalistas) <- comparacion$finalistas$modelo
  resumen_finalistas <- do.call(rbind, lapply(names(diagnosticos_finalistas), function(nombre) {
    dg <- diagnosticos_finalistas[[nombre]]
    fila <- comparacion$tabla[match(nombre, comparacion$tabla$modelo), , drop = FALSE]
    flags <- if (is.null(dg)) rep(NA, 4L) else as.logical(dg$resumen$cumple)
    data.frame(
      modelo = nombre, D = fila$D,
      BIC = fila$BIC, AIC = fila$AIC,
      ajuste_ml_ok = !is.null(dg),
      raices_ok = flags[1], significancia_parametros_ok = flags[2],
      ljung_box_ok = flags[3], normalidad_ok = flags[4],
      stringsAsFactors = FALSE
    )
  }))
  rownames(resumen_finalistas) <- NULL

  list(
    estado = "seleccion_pendiente",
    decisiones = decisiones,
    datos = datos,
    calendario_colombia = calendario_colombia,
    xreg_calendario = xreg_calendario,
    prueba_dias_semana = prueba_dias_semana,
    boxcox = boxcox,
    serie_boxcox = serie_bc,
    serie_boxcox_pre = serie_bc_pre,
    indice_pre = indice_pre,
    integracion_pre = integracion_pre,
    integracion = integracion_final,
    d_pre = d_pre, D_pre = D_pre,
    d = d, D = NA_integer_, D_opciones = D_opciones,
    pruebas_nivel = integracion_pre$prueba_adf,
    pruebas_diferenciada = integracion_final$prueba_adf_final,
    serie_pre_estacionaria = serie_pre_estacionaria,
    serie_sin_atipicos = atipicos_preliminares$serie_ajustada,
    serie_limpia_ruido = serie_limpia_ruido,
    serie_estacionaria = serie_estacionaria_limpia,
    serie_estacionaria_por_D = series_estacionarias,
    serie_identificacion_por_D = series_identificacion,
    ajuste_dia_semana_pre = ajuste_dias_pre,
    ajuste_dia_semana_por_D = ajustes_dia_semana,
    identificacion_pre = identificacion_pre,
    candidatos_pre = candidatos_pre,
    comparacion_pre_sin_constante = comparacion_pre_sin_constante,
    comparacion_pre = comparacion_pre,
    decision_constante_pre = decision_constante_pre,
    xreg_base_pre = xreg_base_pre_completo,
    modelo_provisional = modelo_provisional,
    nombre_modelo_provisional = nombre_provisional,
    orden_provisional = orden_provisional,
    intervencion = intervencion,
    atipicos_preliminares = atipicos_preliminares,
    identificacion = identificacion,
    identificacion_por_D = identificaciones,
    candidatos = candidatos,
    candidatos_por_D = candidatos_por_D,
    comparacion_sin_constante = comparaciones_sin_constante,
    decision_constante_final = decision_constante_final,
    decision_constante_por_D = decisiones_constante,
    xreg_final = xreg_final,
    xreg_por_D = xreg_por_D,
    comparacion_modelos = comparacion,
    comparaciones_por_D = comparaciones_por_D,
    diagnosticos_finalistas = diagnosticos_finalistas,
    resumen_finalistas = resumen_finalistas,
    fecha_intervencion = as.Date(fecha_intervencion),
    frecuencia = as.integer(frecuencia),
    raiz_proyecto = raiz_proyecto
  )
}

#' Finalizar el analisis con el modelo elegido por el usuario
#'
#' Funcion heredada para la fase posterior de estimacion final del SARIMA.
#' La seleccion de etapas 0-3 se guarda por separado y no ejecuta esta funcion.
#'
#' @param resultado Objeto intermedio devuelto por calcular_analisis().
#' @param modelo_elegido Etiqueta exacta de cualquier candidato CSS valido.
#' @return Resultado completo.
finalizar_analisis <- function(resultado, modelo_elegido) {
  if (!is.list(resultado) || !identical(resultado$estado, "seleccion_pendiente")) {
    stop("'resultado' no es una fase pendiente de seleccion de modelo.", call. = FALSE)
  }
  modelo_elegido <- as.character(modelo_elegido)[1]
  tabla_candidatos <- resultado$comparacion_modelos$tabla
  fila_elegida <- match(modelo_elegido, tabla_candidatos$modelo)
  if (length(modelo_elegido) != 1L || is.na(modelo_elegido) ||
      is.na(fila_elegida) || !isTRUE(tabla_candidatos$ajuste_css_ok[fila_elegida]) ||
      !is.finite(tabla_candidatos$AIC[fila_elegida]) ||
      !is.finite(tabla_candidatos$BIC[fila_elegida])) {
    stop("El modelo elegido debe pertenecer a la lista de candidatos CSS validos.",
         call. = FALSE)
  }
  indice_elegido <- fila_elegida
  D_elegido <- as.integer(tabla_candidatos$D[indice_elegido])
  rama_elegida <- paste0("D", D_elegido)
  resultado$d <- as.integer(tabla_candidatos$d[indice_elegido])
  resultado$D <- D_elegido
  resultado$decision_constante_final <- resultado$decision_constante_por_D[[rama_elegida]]
  xreg_modelo_elegido <- resultado$xreg_por_D[[rama_elegida]]$xreg
  resultado$xreg_final <- xreg_modelo_elegido
  resultado$intervencion$xreg <- xreg_modelo_elegido
  modelo_final <- resultado$comparacion_modelos$ajustes_ml[[modelo_elegido]]
  if (is.null(modelo_final)) {
    fila <- tabla_candidatos[indice_elegido, , drop = FALSE]
    modelo_final <- medir_etapa(paste("Reestimacion ML del modelo aprobado:", modelo_elegido),
      ajustar_modelo(
        serie = resultado$serie_sin_atipicos,
        p = fila$p, d = fila$d, q = fila$q,
        P = fila$P, D = fila$D, Q = fila$Q,
        periodo = resultado$frecuencia,
        xreg = xreg_modelo_elegido,
        metodo = "ML"
      )
    )
    resultado$comparacion_modelos$ajustes_ml[[modelo_elegido]] <- modelo_final
  }
  # Dejar el diagnostico del modelo aprobado adjunto al objeto, aunque haya
  # pertenecido a una pareja posterior y no a los dos finalistas iniciales.
  if (is.null(resultado$diagnosticos_finalistas[[modelo_elegido]])) {
    resultado$diagnosticos_finalistas[[modelo_elegido]] <- diagnosticar_modelo(
      modelo_final, periodo = resultado$frecuencia
    )
  }

  archivo_log_final <- file.path(resultado$raiz_proyecto, "salidas",
                                 "registro_deteccion_atipicos.log")
  atipicos <- medir_etapa("Deteccion final de atipicos sobre el modelo elegido",
    detectar_atipicos(
      modelo_final,
      serie = resultado$serie_boxcox,
      fechas = resultado$datos$fechas,
      xreg_intervencion = resultado$intervencion$xreg,
      periodo = resultado$frecuencia,
      delta = resultado$decisiones$delta_TC,
      umbral = resultado$decisiones$umbral_atipicos,
      maxit = resultado$decisiones$maxit_atipicos,
      maxit.iloop = resultado$decisiones$maxit_iloop,
      maxit.oloop = resultado$decisiones$maxit_oloop,
      logfile = archivo_log_final,
      ejecutar = resultado$decisiones$ejecutar_tso
    )
  )

  modelo_diagnostico <- atipicos$modelo_ajustado
  diagnostico_final <- diagnosticar_modelo(modelo_diagnostico,
                                           periodo = resultado$frecuencia)
  tabla_parametros <- diagnostico_final$parametros

  # TSO reestima conjuntamente el ARIMA, los atipicos y los regresores conocidos.
  # La intervencion externa aun no se incorpora: su fuente y forma funcional
  # se decidiran en la etapa SARIMAX. Por tanto, este efecto permanece en cero.
  efecto_preliminar <- resultado$intervencion$efecto
  xreg_evento <- resultado$intervencion$xreg_evento
  if (is.null(xreg_evento)) {
    beta_intervencion_final <- NA_real_
    ee_intervencion_final <- NA_real_
    efecto_intervencion_final <- rep(0, length(resultado$serie_boxcox))
  } else {
    coef_finales <- stats::coef(modelo_diagnostico)
    if (!("intervencion" %in% names(coef_finales))) {
      stop("El ajuste conjunto final no devolvio el coeficiente 'intervencion'. Revise el xreg conocido.",
           call. = FALSE)
    }
    beta_intervencion_final <- unname(coef_finales["intervencion"])
    vcov_final <- tryCatch(stats::vcov(modelo_diagnostico), error = function(e) NULL)
    ee_intervencion_final <- if (!is.null(vcov_final) &&
      "intervencion" %in% rownames(vcov_final) &&
      is.finite(vcov_final["intervencion", "intervencion"]) &&
      vcov_final["intervencion", "intervencion"] >= 0) {
      sqrt(vcov_final["intervencion", "intervencion"])
    } else NA_real_
    efecto_intervencion_final <- as.numeric(xreg_evento[, 1]) * beta_intervencion_final
  }
  resultado$intervencion$efecto_preliminar <- efecto_preliminar
  resultado$intervencion$beta_preliminar <- resultado$intervencion$beta
  resultado$intervencion$error_estandar_preliminar <- resultado$intervencion$error_estandar
  resultado$intervencion$beta <- as.numeric(beta_intervencion_final)
  resultado$intervencion$error_estandar <- as.numeric(ee_intervencion_final)
  resultado$intervencion$efecto <- efecto_intervencion_final
  resultado$intervencion$serie_ajustada <- stats::ts(
    as.numeric(resultado$serie_boxcox) - efecto_intervencion_final,
    frequency = resultado$frecuencia,
    start = stats::start(resultado$serie_boxcox)
  )
  serie_ajustada <- stats::ts(
    as.numeric(atipicos$serie_ajustada) - efecto_intervencion_final,
    frequency = resultado$frecuencia,
    start = stats::start(resultado$serie_boxcox)
  )
  sobre <- sobreajuste(
    modelo_diagnostico,
    serie = atipicos$serie_ajustada,
    xreg = resultado$intervencion$xreg
  )

  resultado$estado <- "finalizado"
  resultado$modelo_final_nombre <- modelo_elegido
  resultado$modelo_seleccionado_sin_atipicos <- modelo_final
  resultado$modelo_final <- modelo_diagnostico
  resultado$modelo_diagnostico <- modelo_diagnostico
  resultado$atipicos <- atipicos
  resultado$diagnostico_final <- diagnostico_final
  resultado$tabla_parametros <- tabla_parametros
  resultado$raices <- diagnostico_final$raices
  resultado$ljung_box <- diagnostico_final$ljung_box
  resultado$normalidad <- diagnostico_final$normalidad
  resultado$acf_residuos <- diagnostico_final$acf_residuos
  resultado$serie_ajustada <- serie_ajustada
  resultado$serie_estacionaria_final <- aplicar_diferencias(
    serie_ajustada, d = resultado$d, D = resultado$D,
    periodo = resultado$frecuencia
  )
  resultado$sobreajuste <- sobre
  comparacion_rama <- resultado$comparacion_modelos$por_D[[rama_elegida]]
  resultado$decision_final <- data.frame(
    modelo = modelo_elegido,
    D = D_elegido,
    criterio_BIC = modelo_elegido == comparacion_rama$mejor_modelo_BIC,
    criterio_AIC = modelo_elegido == comparacion_rama$mejor_modelo_AIC,
    BIC = tabla_candidatos$BIC[indice_elegido],
    AIC = tabla_candidatos$AIC[indice_elegido],
    stringsAsFactors = FALSE
  )
  diagnostico_candidato <- resultado$diagnosticos_finalistas[[modelo_elegido]]
  flags <- as.logical(diagnostico_candidato$resumen$cumple)
  resumen_modelo <- data.frame(
    modelo = modelo_elegido,
    D = D_elegido,
    BIC = tabla_candidatos$BIC[indice_elegido],
    AIC = tabla_candidatos$AIC[indice_elegido],
    raices_ok = flags[1],
    significancia_parametros_ok = flags[2],
    ljung_box_ok = flags[3],
    normalidad_ok = flags[4],
    stringsAsFactors = FALSE
  )
  if (is.null(resultado$resumen_finalistas) || !"modelo" %in% names(resultado$resumen_finalistas)) {
    resultado$resumen_finalistas <- resumen_modelo
  } else if (!modelo_elegido %in% resultado$resumen_finalistas$modelo) {
    resultado$resumen_finalistas <- rbind(resultado$resumen_finalistas, resumen_modelo)
  }
  resultado
}

#' Guardar figuras resumen del analisis
#' @param resultado Salida de ejecutar_analisis().
#' @param carpeta Directorio destino.
guardar_figuras_analisis <- function(resultado, carpeta = "figs") {
  if (!dir.exists(carpeta)) dir.create(carpeta, recursive = TRUE)
  datos <- resultado$datos

  grDevices::png(file.path(carpeta, "01-serie-original.png"),
                 width = 1500, height = 650, res = 150)
  graphics::plot(datos$fechas, datos$conteos, type = "l",
                 xlab = "Fecha", ylab = "Incidentes diarios",
                 main = "Conteo diario de incidentes viales de motocicleta")
  graphics::abline(v = resultado$fecha_intervencion, lty = 3, col = "grey40")
  graphics::legend("topleft", legend = "Inicio de la Cuarentena por la Vida (21-mar-2020)",
                   lty = 3, col = "grey40", bty = "n", cex = 0.8)
  grDevices::dev.off()

  grDevices::png(file.path(carpeta, "02-serie-ajustada.png"),
                 width = 1500, height = 650, res = 150)
  serie_para_grafico <- if (identical(resultado$estado, "finalizado")) {
    resultado$serie_ajustada
  } else resultado$serie_limpia_ruido
  graphics::plot(datos$fechas, resultado$serie_boxcox, type = "l",
                 col = "grey55", xlab = "Fecha", ylab = "Escala transformada",
                 main = "Serie transformada y efectos deterministas")
  graphics::lines(datos$fechas, serie_para_grafico, col = "blue")
  graphics::legend("topleft", legend = c("Box-Cox", "Serie ajustada"),
                   col = c("grey55", "blue"), lty = 1, bty = "n")
  grDevices::dev.off()

  # Se exportan por separado las dos alternativas estacionales que alimentan
  # la identificacion EACF y la seleccion posterior.
  for (rama in c("D0", "D1")) {
    grDevices::png(file.path(carpeta, paste0("03-acf-pacf_", rama, ".png")),
                   width = 1500, height = 700, res = 150)
    graficar_acf_pacf(
      resultado$serie_estacionaria_por_D[[rama]],
      lag_max = min(4 * datos$frecuencia,
                    length(resultado$serie_estacionaria_por_D[[rama]]) - 1L),
      titulo = paste("Serie limpia con", rama)
    )
    grDevices::dev.off()
  }

  if (identical(resultado$estado, "finalizado")) {
    grDevices::png(file.path(carpeta, "04-residuos.png"),
                   width = 1500, height = 700, res = 150)
    e <- resultado$diagnostico_final$residuos
    op <- graphics::par(mfrow = c(2, 2))
    graphics::plot(e, type = "l", main = "Residuos", xlab = "Tiempo", ylab = "Residuo")
    graphics::abline(h = 0, lty = 2)
    forecast::Acf(e, main = "ACF de residuos", lag.max = 4 * datos$frecuencia)
    stats::qqnorm(e, main = "Grafico Q-Q de residuos")
    stats::qqline(e, col = "red")
    graphics::hist(e, breaks = "FD", main = "Distribucion de residuos", xlab = "Residuo")
    graphics::par(op)
    grDevices::dev.off()
  }

  invisible(carpeta)
}
