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
    d_final = NULL,
    D_final = NULL,
    intervencion = NULL,
    incluir_constante = NULL,
    modelo_final = NULL,
    umbral_atipicos = 3.5,
    delta_TC = 0.7,
    maxit_atipicos = 1L,
    maxit_iloop = 4L,
    maxit_oloop = 4L
  )
  defaults[names(decisiones)] <- decisiones
  decisiones <- defaults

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
  if (!is.null(decisiones$incluir_constante) &&
      (length(decisiones$incluir_constante) != 1L ||
       is.na(decisiones$incluir_constante) ||
       !is.logical(decisiones$incluir_constante))) {
    stop("'incluir_constante' debe ser TRUE, FALSE o NULL.", call. = FALSE)
  }
  if (!is.null(decisiones$intervencion)) {
    decisiones$intervencion <- as.character(decisiones$intervencion)
    if (length(decisiones$intervencion) != 1L || is.na(decisiones$intervencion) ||
        !nzchar(trimws(decisiones$intervencion))) {
      stop("'intervencion' debe ser un nombre no vacio o NULL.", call. = FALSE)
    }
  }
  if (!is.null(decisiones$modelo_final)) {
    decisiones$modelo_final <- as.character(decisiones$modelo_final)
    if (length(decisiones$modelo_final) != 1L || is.na(decisiones$modelo_final) ||
        !nzchar(trimws(decisiones$modelo_final))) {
      stop("'modelo_final' debe ser un nombre exacto no vacio o NULL.", call. = FALSE)
    }
  }
  decisiones
}

#' Preparar el analisis hasta comparar y diagnosticar los dos finalistas
#'
#' La primera deteccion de atipicos usa un unico modelo provisional construido
#' con los pares sugeridos por EACF. Despues se corrige la serie, se reevalua la
#' integracion, se vuelve a identificar con EACF y se comparan los candidatos
#' finales. La funcion se detiene para que el usuario elija entre los finalistas.
#'
#' @param archivo Ruta del archivo original.
#' @param fecha_corte Fecha maxima incluida o NULL.
#' @param fecha_intervencion Fecha inicial de la intervencion conocida.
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
  indice_pre <- which(datos$fechas < as.Date(fecha_intervencion))
  if (length(indice_pre) < 100L) {
    stop("La muestra previa a la intervencion no tiene longitud suficiente.",
         call. = FALSE)
  }

  # 1. Transformacion con la muestra previa al evento conocido.
  boxcox <- medir_etapa("2/11 Transformacion Box-Cox",
    perfil_lambda(datos$serie, datos$fechas,
                  fecha_intervencion = fecha_intervencion,
                  periodo = frecuencia)
  )
  serie_bc <- boxcox_tr(datos$serie, boxcox$lambda_usado)
  serie_bc_pre <- stats::ts(as.numeric(serie_bc)[indice_pre], frequency = frecuencia)

  # 2. Integracion inicial con ADF/HEGY y ACF/PACF antes de la intervencion.
  integracion_pre <- medir_etapa("3/11 Integracion inicial: HEGY, ADF y ACF/PACF",
    evaluar_integracion(serie_bc_pre, periodo = frecuencia)
  )
  d_pre <- integracion_pre$d_sugerido
  D_pre <- integracion_pre$D_sugerido
  serie_pre_estacionaria <- aplicar_diferencias(
    serie_bc_pre, d = d_pre, D = D_pre, periodo = frecuencia
  )

  # 3. La EACF limita la lista de modelos provisionales. Esta estimacion se
  # usa unicamente para disponer de un orden fijo al modelar la intervencion
  # conocida y buscar atipicos preliminares.
  identificacion_pre <- medir_etapa("4/11 Identificacion preliminar por ACF/PACF/EACF",
    identificar_serie(serie_pre_estacionaria, lag_max = 4 * frecuencia,
                      ar_max = 6, ma_max = 6)
  )
  candidatos_pre <- construir_candidatos_eacf(
    identificacion_pre, serie_pre_estacionaria, periodo = frecuencia,
    pares_eacf_override = decisiones$pares_eacf
  )
  comparacion_pre_sin_constante <- medir_etapa("5/11 Comparacion provisional sin constante/deriva",
    comparar_modelos(
      serie = serie_bc_pre, d = d_pre, D = D_pre,
      periodo = frecuencia, candidatos = candidatos_pre$candidatos,
      mostrar_progreso = TRUE, cada = 8L, criterios_ml = "BIC"
    )
  )
  decision_constante_pre <- decidir_constante(
    serie = serie_bc_pre, d = d_pre, D = D_pre, periodo = frecuencia,
    serie_modelo = serie_bc_pre,
    modelo_referencia = comparacion_pre_sin_constante$mejor_modelo,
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
  comparacion_pre <- if (is.null(xreg_base_pre)) {
    comparacion_pre_sin_constante
  } else medir_etapa("5b/11 Reestimacion provisional con constante/deriva",
    comparar_modelos(
      serie = serie_bc_pre, d = d_pre, D = D_pre,
      periodo = frecuencia, xreg = xreg_base_pre,
      candidatos = candidatos_pre$candidatos,
      mostrar_progreso = TRUE, cada = 8L, criterios_ml = "BIC"
    )
  )
  modelo_provisional <- comparacion_pre$mejor_modelo
  orden_ml <- as.integer(forecast::arimaorder(modelo_provisional))
  orden_provisional <- c(orden_ml[1], d_pre, orden_ml[3],
                         orden_ml[4], D_pre, orden_ml[6])
  nombre_provisional <- comparacion_pre$mejor_modelo_BIC

  # 4. La intervencion conocida se compara con el mismo ruido provisional.
  intervencion <- medir_etapa("6/11 Comparacion de respuestas de intervencion",
    ajustar_intervencion(
      serie = serie_bc,
      fechas = datos$fechas,
      fecha_intervencion = fecha_intervencion,
      orden_base = orden_provisional,
      seleccion_manual = decisiones$intervencion,
      xreg_base = xreg_base_pre_completo
    )
  )

  # 5. Chen-Liu preliminar: un solo modelo provisional, orden fijo y regresor
  # de intervencion conocido. Nunca se ejecuta auto.arima dentro del detector.
  raiz_proyecto <- dirname(dirname(normalizePath(archivo, winslash = "/",
                                                   mustWork = TRUE)))
  archivo_log_pre <- file.path(raiz_proyecto, "salidas",
                               "registro_atipicos_preliminares.log")
  atipicos_preliminares <- medir_etapa("7/11 Deteccion preliminar con orden fijo",
    detectar_atipicos(
      modelo_provisional, serie = serie_bc, fechas = datos$fechas,
      xreg_intervencion = intervencion$xreg,
      periodo = frecuencia,
      delta = decisiones$delta_TC,
      umbral = decisiones$umbral_atipicos,
      maxit = decisiones$maxit_atipicos,
      maxit.iloop = decisiones$maxit_iloop,
      maxit.oloop = decisiones$maxit_oloop,
      logfile = archivo_log_pre
    )
  )

  # La estimacion conjunta de Chen-Liu actualiza tanto los efectos atipicos
  # como los regresores conocidos. Se usa el coeficiente actualizado de la
  # intervencion para depurar la serie antes de revisar d y D.
  intervencion$beta_ajuste_conjunto_preliminar <- intervencion$beta
  intervencion$error_estandar_ajuste_conjunto_preliminar <- intervencion$error_estandar
  intervencion$efecto_ajuste_inicial <- intervencion$efecto
  if (!is.null(intervencion$xreg_evento)) {
    coef_preliminares <- stats::coef(atipicos_preliminares$modelo_ajustado)
    if (!("intervencion" %in% names(coef_preliminares))) {
      stop("El ajuste conjunto preliminar no devolvio el coeficiente 'intervencion'. Revise los regresores conocidos.",
           call. = FALSE)
    }
    intervencion$beta <- unname(coef_preliminares["intervencion"])
    vcov_preliminar <- tryCatch(stats::vcov(atipicos_preliminares$modelo_ajustado),
                                error = function(e) NULL)
    intervencion$error_estandar <- if (!is.null(vcov_preliminar) &&
      "intervencion" %in% rownames(vcov_preliminar) &&
      is.finite(vcov_preliminar["intervencion", "intervencion"]) &&
      vcov_preliminar["intervencion", "intervencion"] >= 0) {
      sqrt(vcov_preliminar["intervencion", "intervencion"])
    } else NA_real_
    intervencion$efecto <- as.numeric(intervencion$xreg_evento[, 1]) * intervencion$beta
  } else {
    intervencion$beta <- NA_real_
    intervencion$error_estandar <- NA_real_
    intervencion$efecto <- rep(0, length(serie_bc))
  }
  intervencion$serie_ajustada <- stats::ts(
    as.numeric(serie_bc) - intervencion$efecto,
    frequency = frecuencia,
    start = stats::start(serie_bc)
  )

  # 6. Se retiran los efectos atipicos preliminares y la respuesta de la
  # intervencion conocida, ya reestimada conjuntamente, antes de revisar d y D.
  serie_sin_atipicos <- as.numeric(atipicos_preliminares$serie_ajustada)
  serie_limpia_ruido <- stats::ts(
    serie_sin_atipicos - intervencion$efecto,
    frequency = frecuencia,
    start = stats::start(serie_bc)
  )
  integracion_final <- medir_etapa("8/11 Revaloracion de integracion e identificacion",
    evaluar_integracion(serie_limpia_ruido, periodo = frecuencia)
  )
  d <- if (is.null(decisiones$d_final)) integracion_final$d_sugerido else decisiones$d_final
  D <- if (is.null(decisiones$D_final)) integracion_final$D_sugerido else decisiones$D_final
  serie_estacionaria_limpia <- aplicar_diferencias(
    serie_limpia_ruido, d = d, D = D, periodo = frecuencia
  )
  identificacion <- identificar_serie(
    serie_estacionaria_limpia,
    lag_max = 4 * frecuencia, ar_max = 6, ma_max = 6
  )
  candidatos <- construir_candidatos_eacf(
    identificacion, serie_estacionaria_limpia,
    periodo = frecuencia,
    pares_eacf_override = decisiones$pares_eacf
  )

  # 7. La EACF y la firma estacional reducen la rejilla. Los criterios CSS se
  # calculan en muestra comun; solo el mejor BIC y el mejor AIC pasan a ML.
  # La constante/deriva se decide nuevamente porque d y D pueden cambiar tras
  # retirar los efectos preliminares. El contraste SW usa la serie sin el evento;
  # si SW no existe, el modelo de referencia mantiene la intervencion conocida.
  comparacion_sin_constante <- medir_etapa("9/11 Comparacion final sin constante/deriva",
    comparar_modelos(
      serie = atipicos_preliminares$serie_ajustada,
      d = d, D = D, periodo = frecuencia,
      xreg = intervencion$xreg_evento,
      candidatos = candidatos$candidatos,
      mostrar_progreso = TRUE, cada = 8L, criterios_ml = "BIC",
      parametros_adicionales = as.integer(grepl("^Gradual", intervencion$tipo_elegido))
    )
  )
  decision_constante_final <- decidir_constante(
    serie = serie_limpia_ruido, d = d, D = D, periodo = frecuencia,
    serie_modelo = atipicos_preliminares$serie_ajustada,
    modelo_referencia = comparacion_sin_constante$mejor_modelo,
    xreg_modelo = intervencion$xreg_evento,
    manual = decisiones$incluir_constante
  )
  xreg_base_final <- crear_xreg_constante(
    n = length(serie_bc), d = d, D = D,
    incluir = decision_constante_final$incluir
  )
  xreg_final <- combinar_xreg(xreg_base_final, intervencion$xreg_evento)
  intervencion$xreg_preliminar <- intervencion$xreg
  intervencion$xreg_base_pre <- intervencion$xreg_base
  intervencion$xreg_base_final <- xreg_base_final
  intervencion$xreg <- xreg_final
  intervencion$xreg_base <- xreg_base_final
  comparacion <- medir_etapa("10/11 Comparacion final AIC/BIC y reestimacion de los dos finalistas",
    comparar_modelos(
      serie = atipicos_preliminares$serie_ajustada,
      d = d, D = D, periodo = frecuencia,
      xreg = xreg_final,
      candidatos = candidatos$candidatos,
      mostrar_progreso = TRUE, cada = 8L,
      criterios_ml = c("BIC", "AIC"),
      parametros_adicionales = as.integer(grepl("^Gradual", intervencion$tipo_elegido))
    )
  )

  diagnosticos_finalistas <- medir_etapa("11/11 Diagnostico de los dos finalistas",
    lapply(comparacion$finalistas$modelo, function(nombre) {
      diagnosticar_modelo(comparacion$ajustes_ml[[nombre]], periodo = frecuencia)
    })
  )
  names(diagnosticos_finalistas) <- comparacion$finalistas$modelo
  resumen_finalistas <- do.call(rbind, lapply(names(diagnosticos_finalistas), function(nombre) {
    dg <- diagnosticos_finalistas[[nombre]]
    c <- dg$resumen$cumple
    data.frame(
      modelo = nombre,
      BIC = comparacion$tabla$BIC[match(nombre, comparacion$tabla$modelo)],
      AIC = comparacion$tabla$AIC[match(nombre, comparacion$tabla$modelo)],
      raices_ok = c[1],
      significancia_parametros_ok = c[2],
      ljung_box_ok = c[3],
      normalidad_ok = c[4],
      stringsAsFactors = FALSE
    )
  }))
  rownames(resumen_finalistas) <- NULL

  list(
    estado = "seleccion_pendiente",
    decisiones = decisiones,
    datos = datos,
    boxcox = boxcox,
    serie_boxcox = serie_bc,
    serie_boxcox_pre = serie_bc_pre,
    indice_pre = indice_pre,
    integracion_pre = integracion_pre,
    integracion = integracion_final,
    d_pre = d_pre, D_pre = D_pre,
    d = d, D = D,
    pruebas_nivel = integracion_pre$prueba_adf,
    pruebas_diferenciada = integracion_final$prueba_adf_final,
    serie_pre_estacionaria = serie_pre_estacionaria,
    serie_sin_atipicos = atipicos_preliminares$serie_ajustada,
    serie_limpia_ruido = serie_limpia_ruido,
    serie_estacionaria = serie_estacionaria_limpia,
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
    candidatos = candidatos,
    comparacion_sin_constante = comparacion_sin_constante,
    decision_constante_final = decision_constante_final,
    xreg_base_final = xreg_base_final,
    comparacion_modelos = comparacion,
    diagnosticos_finalistas = diagnosticos_finalistas,
    resumen_finalistas = resumen_finalistas,
    fecha_intervencion = as.Date(fecha_intervencion),
    frecuencia = as.integer(frecuencia),
    raiz_proyecto = raiz_proyecto
  )
}

#' Finalizar el analisis con el modelo elegido por el usuario
#'
#' La eleccion debe ser uno de los modelos que aparecen como finalistas por AIC
#' o BIC. A partir de aqui se ejecuta una unica deteccion final de atipicos con
#' ese orden fijo y se entrega el diagnostico completo.
#'
#' @param resultado Objeto intermedio devuelto por calcular_analisis().
#' @param modelo_elegido Etiqueta exacta de uno de los modelos finalistas.
#' @return Resultado completo.
finalizar_analisis <- function(resultado, modelo_elegido) {
  if (!is.list(resultado) || !identical(resultado$estado, "seleccion_pendiente")) {
    stop("'resultado' no es una fase pendiente de seleccion de modelo.", call. = FALSE)
  }
  modelo_elegido <- as.character(modelo_elegido)[1]
  finalistas <- resultado$comparacion_modelos$finalistas$modelo
  if (length(modelo_elegido) != 1L || is.na(modelo_elegido) ||
      !modelo_elegido %in% finalistas) {
    stop("Elija exactamente uno de los finalistas: ",
         paste(finalistas, collapse = " | "), call. = FALSE)
  }
  modelo_final <- resultado$comparacion_modelos$ajustes_ml[[modelo_elegido]]
  if (is.null(modelo_final)) stop("No esta disponible el ajuste ML del modelo elegido.")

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
      logfile = archivo_log_final
    )
  )

  modelo_diagnostico <- atipicos$modelo_ajustado
  diagnostico_final <- diagnosticar_modelo(modelo_diagnostico,
                                           periodo = resultado$frecuencia)
  tabla_parametros <- diagnostico_final$parametros

  # TSO reestima conjuntamente el ARIMA, los atipicos y los regresores conocidos.
  # Por ello se actualiza el efecto de la intervencion con el coeficiente final,
  # no con el valor preliminar usado para depurar la identificacion.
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
  resultado$decision_final <- data.frame(
    modelo = modelo_elegido,
    criterio_BIC = modelo_elegido == resultado$comparacion_modelos$mejor_modelo_BIC,
    criterio_AIC = modelo_elegido == resultado$comparacion_modelos$mejor_modelo_AIC,
    stringsAsFactors = FALSE
  )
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
  graphics::abline(v = resultado$fecha_intervencion, lty = 2, col = "red")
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

  grDevices::png(file.path(carpeta, "03-acf-pacf.png"),
                 width = 1500, height = 700, res = 150)
  graficar_acf_pacf(resultado$serie_estacionaria,
                    lag_max = 4 * datos$frecuencia,
                    titulo = "Serie limpia y diferenciada")
  grDevices::dev.off()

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
