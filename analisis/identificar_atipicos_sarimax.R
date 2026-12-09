# -----------------------------------------------------------------------------
# IDENTIFICACION DE ATIPICOS EN LOS DOS COFINALISTAS SARIMAX (d=1, D=0)
#
# Este script realiza un analisis de sensibilidad Chen-Liu por separado para
# los dos cofinalistas. No selecciona un ganador, no reemplaza la serie original
# y no modifica las caches ni los resultados del refinamiento.
#
# La deteccion reestima internamente cada estructura ARIMA con orden fijo y con
# los once regresores exogenos definitivos. No ejecuta auto.arima ni una nueva
# busqueda de ordenes.
#
# Uso desde la raiz del proyecto:
#   source("analisis/identificar_atipicos_sarimax.R")
# o desde terminal:
#   Rscript analisis/identificar_atipicos_sarimax.R
# -----------------------------------------------------------------------------

# 1. Raiz del proyecto ---------------------------------------------------------
argumentos <- commandArgs(trailingOnly = FALSE)
archivo_script <- sub("^--file=", "", argumentos[grepl("^--file=", argumentos)])

if (length(archivo_script) == 1L && nzchar(archivo_script)) {
  raiz <- normalizePath(file.path(dirname(archivo_script), ".."),
                        winslash = "/", mustWork = TRUE)
} else if (file.exists(file.path(getwd(), "README.md")) &&
           dir.exists(file.path(getwd(), "R"))) {
  raiz <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
} else {
  stop("Ejecute este archivo desde la raiz del proyecto o mediante Rscript.",
       call. = FALSE)
}

# 2. Dependencias y archivos ---------------------------------------------------
paquetes <- c("forecast", "tsoutliers")
faltantes <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltantes)) {
  stop("Faltan paquetes requeridos: ", paste(faltantes, collapse = ", "),
       ". Instálelos antes de continuar.", call. = FALSE)
}

archivo_base <- file.path(raiz, "salidas", "fase_etapas_0_3.rds")
archivo_refinamiento <- file.path(raiz, "salidas", "refinamiento_sarimax",
                                  "refinamiento_sarimax.rds")
if (!file.exists(archivo_base)) {
  stop("No se encontro la cache salidas/fase_etapas_0_3.rds.", call. = FALSE)
}
if (!file.exists(archivo_refinamiento)) {
  stop("No se encontro salidas/refinamiento_sarimax/refinamiento_sarimax.rds.",
       call. = FALSE)
}

# Cargar exclusivamente el modulo de diagnostico. No se ejecutan los flujos
# de las etapas 0-5 ni sus scripts de estimacion.
sys.source(file.path(raiz, "R", "06_diagnostico.R"), envir = environment())

base <- readRDS(archivo_base)
refinamiento <- readRDS(archivo_refinamiento)

if (!identical(refinamiento$estado, "refinamiento_completado")) {
  stop("El RDS de refinamiento no tiene estado 'refinamiento_completado'.",
       call. = FALSE)
}
if (is.null(base$datos$fechas) || is.null(base$serie_sin_atipicos) ||
    is.null(base$xreg_calendario) || is.null(base$frecuencia)) {
  stop("La cache de etapas 0-3 no contiene fechas, serie, calendario y frecuencia.",
       call. = FALSE)
}

fechas <- as.Date(base$datos$fechas)
serie <- as.numeric(base$serie_sin_atipicos)
periodo <- as.integer(base$frecuencia)
if (periodo != 7L) stop("Se esperaba periodo estacional 7.", call. = FALSE)
if (length(fechas) != length(serie) || anyNA(fechas) || anyDuplicated(fechas) ||
    any(!is.finite(serie))) {
  stop("La serie o las fechas no tienen una correspondencia valida y completa.",
       call. = FALSE)
}
if (length(fechas) > 1L && any(diff(fechas) <= 0)) {
  stop("Las fechas deben estar ordenadas cronologicamente.", call. = FALSE)
}

# Serie ya transformada con Box-Cox (lambda fijado en 0.68 en el proyecto).
y <- stats::ts(serie, frequency = periodo)

# Recuperar los parametros vigentes sin cambiar el interruptor del flujo
# historico (ejecutar_tso permanece FALSE).
sys.source(file.path(raiz, "config", "decisiones_analisis.R"),
           envir = environment())
if (!exists("decisiones_analisis") || !is.list(decisiones_analisis)) {
  stop("No se pudo cargar config/decisiones_analisis.R.", call. = FALSE)
}

# 3. Candidatos y regresores exogenos -----------------------------------------
modelos_objetivo <- list(
  list(
    id = "SARIMAX_1_1_1_0_0_1",
    etiqueta = "SARIMAX(1,1,1)(0,0,1)[7]",
    clave = "d1_SARIMAX.1.0.1..0.0.1..7.",
    orden = c(1L, 1L, 1L, 0L, 0L, 1L)
  ),
  list(
    id = "SARIMAX_1_1_1_1_0_0",
    etiqueta = "SARIMAX(1,1,1)(1,0,0)[7]",
    clave = "d1_SARIMAX.1.0.1..1.0.0..7.",
    orden = c(1L, 1L, 1L, 1L, 0L, 0L)
  )
)

exogenas_esperadas <- c(
  "dia_lunes", "dia_martes", "dia_miercoles", "dia_jueves",
  "dia_viernes", "dia_sabado", "festivo_fijo", "festivo_ley_emiliani",
  "jueves_santo", "viernes_santo", "retorno_martes_posterior_festivo"
)

calendario <- as.data.frame(base$xreg_calendario, check.names = FALSE)
if (nrow(calendario) != length(y)) {
  stop("La matriz calendario no tiene el mismo numero de filas que la serie.",
       call. = FALSE)
}

# Verificar matriz fija antes de ejecutar Chen-Liu.
validar_matriz_xreg <- function(xreg, nombre_modelo) {
  xreg <- as.matrix(xreg)
  storage.mode(xreg) <- "double"
  if (nrow(xreg) != length(y) || ncol(xreg) != length(exogenas_esperadas)) {
    stop("La matriz exogena de ", nombre_modelo,
         " no tiene las dimensiones esperadas.", call. = FALSE)
  }
  if (any(!is.finite(xreg))) {
    stop("La matriz exogena de ", nombre_modelo,
         " contiene valores no finitos.", call. = FALSE)
  }
  normas <- sqrt(colSums(xreg^2))
  if (any(!is.finite(normas) | normas <= 0)) {
    stop("La matriz exogena de ", nombre_modelo,
         " contiene columnas nulas.", call. = FALSE)
  }
  resumir_rango <- function(m) {
    normas_m <- sqrt(colSums(m^2))
    if (any(!is.finite(normas_m) | normas_m <= 0)) {
      return(list(rango = 0L, condicion = Inf))
    }
    m_norm <- sweep(m, 2L, normas_m, "/")
    valores <- svd(m_norm, nu = 0L, nv = 0L)$d
    list(
      rango = qr(m_norm, tol = 1e-9)$rank,
      condicion = if (length(valores) && min(valores) > 0) {
        max(valores) / min(valores)
      } else Inf
    )
  }
  info_nivel <- resumir_rango(xreg)
  xreg_d1 <- apply(xreg, 2L, function(v) diff(as.numeric(v), differences = 1L))
  xreg_d1 <- as.matrix(xreg_d1)
  colnames(xreg_d1) <- colnames(xreg)
  info_d1 <- resumir_rango(xreg_d1)
  if (info_nivel$rango != ncol(xreg) || info_d1$rango != ncol(xreg)) {
    stop("Los once regresores fijos no tienen rango completo en niveles y/o despues de d=1 para ",
         nombre_modelo, ". No se inicia la deteccion.", call. = FALSE)
  }
  list(
    xreg = xreg,
    rango_nivel = info_nivel$rango,
    condicion_nivel = info_nivel$condicion,
    rango_d1 = info_d1$rango,
    condicion_d1 = info_d1$condicion
  )
}

# 4. Preparar carpeta y parametros --------------------------------------------
directorio_salida <- file.path(raiz, "salidas",
                                "identificacion_atipicos_sarimax_d1")
dir.create(directorio_salida, recursive = TRUE, showWarnings = FALSE)

# Evitar mezclar resultados de ejecuciones anteriores con una nueva corrida.
# Los archivos previos se conservan en una carpeta historica y el directorio
# principal queda limpio para que un error no deje CSV/RDS antiguos aparentando
# ser resultados de la ejecucion actual.
patron_salidas <- paste0(
  "^(SARIMAX_1_1_1_0_0_1|SARIMAX_1_1_1_1_0_0)_.*|",
  "^(resumen_ejecucion\\.csv|comparacion_atipicos_finalistas\\.csv|",
  "preflight_matriz_exogena\\.csv|identificacion_atipicos_finalistas\\.rds)$"
)
archivos_previos <- list.files(directorio_salida, full.names = TRUE,
                               recursive = FALSE, all.files = FALSE)
archivos_previos <- archivos_previos[!dir.exists(archivos_previos) &
                                       grepl(patron_salidas, basename(archivos_previos))]
if (length(archivos_previos)) {
  marca_tiempo <- format(Sys.time(), "%Y%m%d_%H%M%S")
  carpeta_historica <- file.path(
    directorio_salida, paste0("historico_ejecuciones_anteriores_", marca_tiempo)
  )
  dir.create(carpeta_historica, recursive = TRUE, showWarnings = FALSE)
  for (archivo_anterior in archivos_previos) {
    destino_anterior <- file.path(carpeta_historica, basename(archivo_anterior))
    movido <- file.rename(archivo_anterior, destino_anterior)
    if (!movido) {
      copiado <- file.copy(archivo_anterior, destino_anterior, overwrite = TRUE)
      if (!copiado) {
        stop("No se pudo archivar el resultado previo: ", archivo_anterior,
             call. = FALSE)
      }
      unlink(archivo_anterior)
    }
  }
  message("Resultados de ejecuciones anteriores archivados en: ", carpeta_historica)
}

# Se leen los parametros ya definidos en config/decisiones_analisis.R.
# El flujo antiguo sigue con ejecutar_tso=FALSE; este script independiente
# usa los valores sin reactivar las etapas 0-3.
umbral_atipicos <- as.numeric(decisiones_analisis$umbral_atipicos)
delta_TC <- as.numeric(decisiones_analisis$delta_TC)
maxit_atipicos <- as.integer(decisiones_analisis$maxit_atipicos)
maxit_iloop <- as.integer(decisiones_analisis$maxit_iloop)
maxit_oloop <- as.integer(decisiones_analisis$maxit_oloop)
tipos_atipicos <- c("AO", "IO", "LS", "TC")
if (length(umbral_atipicos) != 1L || !is.finite(umbral_atipicos) ||
    length(delta_TC) != 1L || !is.finite(delta_TC) ||
    length(maxit_atipicos) != 1L || is.na(maxit_atipicos) ||
    length(maxit_iloop) != 1L || is.na(maxit_iloop) ||
    length(maxit_oloop) != 1L || is.na(maxit_oloop)) {
  stop("Los parametros Chen-Liu de config/decisiones_analisis.R no son validos.",
       call. = FALSE)
}

preflight <- list()
resultados <- list()
resumen_ejecucion <- list()

crear_tabla_candidatos <- function(mo, estado, id, etiqueta) {
  columnas <- c("id_modelo", "modelo", "estado_filtro", "fecha", "tipo",
                "indice", "coeficiente_candidato", "estadistico")
  if (is.null(mo) || !is.data.frame(mo) || !nrow(mo)) {
    return(data.frame(
      id_modelo = character(), modelo = character(), estado_filtro = character(),
      fecha = as.Date(character()), tipo = character(), indice = integer(),
      coeficiente_candidato = numeric(), estadistico = numeric(),
      stringsAsFactors = FALSE
    ))
  }
  if (!("ind" %in% names(mo)) || !("type" %in% names(mo))) {
    stop("La tabla de candidatos del detector no contiene ind y type.", call. = FALSE)
  }
  indices <- as.integer(as.character(mo$ind))
  if (anyNA(indices) || any(indices < 1L | indices > length(fechas))) {
    stop("La tabla de candidatos contiene índices fuera del calendario.", call. = FALSE)
  }
  coef <- if ("coefhat" %in% names(mo)) as.numeric(as.character(mo$coefhat)) else rep(NA_real_, nrow(mo))
  tstat <- if ("tstat" %in% names(mo)) as.numeric(as.character(mo$tstat)) else rep(NA_real_, nrow(mo))
  out <- data.frame(
    id_modelo = id, modelo = etiqueta, estado_filtro = estado,
    fecha = fechas[indices], tipo = as.character(mo$type), indice = indices,
    coeficiente_candidato = coef, estadistico = tstat,
    stringsAsFactors = FALSE
  )
  out[order(out$fecha, out$tipo), columnas, drop = FALSE]
}

# 5. Ejecutar cada cofinalista de forma aislada -------------------------------
for (spec in modelos_objetivo) {
  id <- spec$id
  message("\n================================================")
  message("Identificacion de atipicos: ", spec$etiqueta)
  message("================================================")

  z <- refinamiento$resultados[[spec$clave]]
  if (is.null(z)) {
    resumen_ejecucion[[id]] <- data.frame(
      id = id, modelo = spec$etiqueta, estado = "ERROR",
      motivo = paste("No se encontro el resultado", spec$clave),
      n_atipicos = NA_integer_, stringsAsFactors = FALSE
    )
    next
  }
  if (!identical(as.integer(z$d), 1L) || !identical(as.integer(z$D), 0L)) {
    resumen_ejecucion[[id]] <- data.frame(
      id = id, modelo = spec$etiqueta, estado = "ERROR",
      motivo = "El resultado no corresponde a d=1,D=0.",
      n_atipicos = NA_integer_, stringsAsFactors = FALSE
    )
    next
  }

  modelo <- z$ajuste_final$ajuste
  if (is.null(modelo)) {
    resumen_ejecucion[[id]] <- data.frame(
      id = id, modelo = spec$etiqueta, estado = "ERROR",
      motivo = "No se encontro el ajuste final del candidato.",
      n_atipicos = NA_integer_, stringsAsFactors = FALSE
    )
    next
  }
  # forecast::arimaorder() devuelve siete componentes: p,d,q,P,D,Q,m.
  # spec$orden guarda los seis órdenes ARIMA; el periodo estacional se valida
  # por separado para evitar rechazar objetos correctos por una diferencia
  # de longitud en la representación.
  orden_real <- as.integer(forecast::arimaorder(modelo))
  orden_esperado <- as.integer(c(spec$orden, periodo))
  nombres_parametros <- names(stats::coef(modelo))
  if (any(grepl("^(drift|intercept|mean)$", nombres_parametros, ignore.case = TRUE))) {
    resumen_ejecucion[[id]] <- data.frame(
      id = id, modelo = spec$etiqueta, estado = "ERROR",
      motivo = "El ajuste contiene un termino deterministico inesperado; se esperaba d=1 sin deriva.",
      n_atipicos = NA_integer_, stringsAsFactors = FALSE
    )
    next
  }
  if (length(orden_real) != 7L ||
      !identical(unname(orden_real), unname(orden_esperado))) {
    resumen_ejecucion[[id]] <- data.frame(
      id = id, modelo = spec$etiqueta, estado = "ERROR",
      motivo = paste0(
        "Orden del ajuste RDS no coincide con el esperado. ",
        "Encontrado [p,d,q,P,D,Q,m] = ",
        paste(orden_real, collapse = ","),
        "; esperado [p,d,q,P,D,Q,m] = ",
        paste(orden_esperado, collapse = ","), "."
      ),
      n_atipicos = NA_integer_, stringsAsFactors = FALSE
    )
    next
  }

  nombres_xreg <- as.character(z$exogenas_finales)
  nombres_xreg_ajuste <- as.character(z$ajuste_final$xreg_nombres)
  if (length(nombres_xreg_ajuste) != length(exogenas_esperadas) ||
      !setequal(nombres_xreg_ajuste, exogenas_esperadas) ||
      !setequal(nombres_xreg_ajuste, nombres_xreg)) {
    resumen_ejecucion[[id]] <- data.frame(
      id = id, modelo = spec$etiqueta, estado = "ERROR",
      motivo = "Los nombres exógenos del ajuste final no coinciden con los regresores guardados en el refinamiento.",
      n_atipicos = NA_integer_, stringsAsFactors = FALSE
    )
    next
  }
  if (!all(nombres_xreg %in% names(stats::coef(modelo)))) {
    resumen_ejecucion[[id]] <- data.frame(
      id = id, modelo = spec$etiqueta, estado = "ERROR",
      motivo = "El ajuste almacenado no contiene coeficientes para todos los regresores exógenos finales.",
      n_atipicos = NA_integer_, stringsAsFactors = FALSE
    )
    next
  }
  if (length(nombres_xreg) != length(exogenas_esperadas) ||
      !setequal(nombres_xreg, exogenas_esperadas)) {
    resumen_ejecucion[[id]] <- data.frame(
      id = id, modelo = spec$etiqueta, estado = "ERROR",
      motivo = paste0("Los regresores finales no coinciden con las once variables esperadas. Encontrados: ",
                      paste(nombres_xreg, collapse = ";")),
      n_atipicos = NA_integer_, stringsAsFactors = FALSE
    )
    next
  }

  xreg <- as.matrix(calendario[, nombres_xreg, drop = FALSE])
  validacion_xreg <- tryCatch(
    validar_matriz_xreg(xreg, spec$etiqueta),
    error = function(e) e
  )
  if (inherits(validacion_xreg, "error")) {
    resumen_ejecucion[[id]] <- data.frame(
      id = id, modelo = spec$etiqueta, estado = "ERROR",
      motivo = conditionMessage(validacion_xreg),
      n_atipicos = NA_integer_, stringsAsFactors = FALSE
    )
    next
  }
  xreg <- validacion_xreg$xreg
  colnames(xreg) <- nombres_xreg
  preflight[[id]] <- data.frame(
    id = id, modelo = spec$etiqueta, n = nrow(xreg), n_regresores = ncol(xreg),
    rango_nivel = validacion_xreg$rango_nivel,
    condicion_escalada_nivel = validacion_xreg$condicion_nivel,
    rango_d1 = validacion_xreg$rango_d1,
    condicion_escalada_d1 = validacion_xreg$condicion_d1,
    stringsAsFactors = FALSE
  )

  archivo_log <- file.path(directorio_salida, paste0(id, "_registro.txt"))
  if (file.exists(archivo_log)) file.remove(archivo_log)
  writeLines(c(
    paste("Modelo:", spec$etiqueta),
    paste("Fecha de ejecucion:", Sys.time()),
    paste("Observaciones:", length(y)),
    paste("Periodo:", periodo),
    paste("Box-Cox lambda fijado en el proyecto:", 0.68),
    paste("Regresores:", paste(nombres_xreg, collapse = ", ")),
    paste("Orden fijo:", paste(orden_real, collapse = ", ")),
    paste("Tipos:", paste(tipos_atipicos, collapse = ", ")),
    paste("Umbral:", umbral_atipicos),
    paste("Delta TC:", delta_TC),
    paste("maxit:", maxit_atipicos),
    paste("maxit.iloop:", maxit_iloop),
    paste("maxit.oloop:", maxit_oloop),
    paste("Rango xreg fijo en niveles:", validacion_xreg$rango_nivel),
    paste("Condicion escalada en niveles:", signif(validacion_xreg$condicion_nivel, 6)),
    paste("Rango xreg fijo despues de d=1:", validacion_xreg$rango_d1),
    paste("Condicion escalada despues de d=1:", signif(validacion_xreg$condicion_d1, 6)),
    "La serie original y el RDS de refinamiento no se modifican."
  ), con = archivo_log)

  message("Preflight xreg: rango en niveles = ", validacion_xreg$rango_nivel,
          "/", ncol(xreg), "; rango tras d=1 = ", validacion_xreg$rango_d1,
          "/", ncol(xreg), "; condicion tras d=1 = ",
          signif(validacion_xreg$condicion_d1, 5))
  message("Procesando Chen-Liu con orden fijo; no se ejecuta auto.arima.")

  deteccion <- tryCatch(
    detectar_atipicos(
      modelo = modelo,
      serie = y,
      fechas = fechas,
      xreg_intervencion = xreg,
      periodo = periodo,
      delta = delta_TC,
      umbral = umbral_atipicos,
      maxit = maxit_atipicos,
      maxit.iloop = maxit_iloop,
      maxit.oloop = maxit_oloop,
      logfile = archivo_log,
      ejecutar = TRUE
    ),
    error = function(e) e
  )

  if (inherits(deteccion, "error")) {
    detalle <- conditionMessage(deteccion)
    cat("\nERROR DE DETECCION:\n", detalle, "\n", file = archivo_log,
        append = TRUE)
    resultados[[id]] <- list(
      estado = "error", modelo = spec$etiqueta, orden = orden_real,
      error = detalle, log = archivo_log
    )
    resumen_ejecucion[[id]] <- data.frame(
      id = id, modelo = spec$etiqueta, estado = "ERROR",
      motivo = detalle, n_atipicos = NA_integer_,
      stringsAsFactors = FALSE
    )
    message("Error en ", spec$etiqueta, ": ", detalle)
    next
  }

  tabla <- deteccion$tabla
  tabla$id_modelo <- id
  tabla$modelo <- spec$etiqueta
  tabla <- tabla[, c("id_modelo", "modelo", "fecha", "tipo", "indice",
                     "efecto_estimado", "estadistico"), drop = FALSE]
  utils::write.csv(
    tabla,
    file = file.path(directorio_salida, paste0(id, "_atipicos.csv")),
    row.names = FALSE, na = "", fileEncoding = "UTF-8"
  )

  candidatos_localizados <- crear_tabla_candidatos(
    deteccion$ajuste$candidatos_localizados_detalle,
    "localizado_por_etapa_I", id, spec$etiqueta
  )
  candidatos_retenidos_qr <- crear_tabla_candidatos(
    deteccion$ajuste$candidatos_retenidos_rango,
    "retenido_por_filtro_QR", id, spec$etiqueta
  )
  candidatos_descartados_qr <- crear_tabla_candidatos(
    deteccion$ajuste$candidatos_descartados_rango,
    "descartado_por_filtro_QR", id, spec$etiqueta
  )
  for (salida_candidatos in list(
    list(tabla = candidatos_localizados, sufijo = "candidatos_localizados"),
    list(tabla = candidatos_retenidos_qr, sufijo = "candidatos_retenidos_qr"),
    list(tabla = candidatos_descartados_qr, sufijo = "candidatos_descartados_qr")
  )) {
    utils::write.csv(
      salida_candidatos$tabla,
      file = file.path(directorio_salida,
                       paste0(id, "_", salida_candidatos$sufijo, ".csv")),
      row.names = FALSE, na = "", fileEncoding = "UTF-8"
    )
  }

  serie_ajustada <- as.numeric(deteccion$serie_ajustada)
  efecto <- deteccion$efecto_atipicos
  if (is.null(efecto)) efecto <- rep(0, length(y))
  efecto <- as.numeric(efecto)
  if (length(serie_ajustada) != length(y) || length(efecto) != length(y)) {
    stop("La salida de Chen-Liu no conserva la longitud original para ", id,
         ". No se exporta la serie ajustada.", call. = FALSE)
  }
  tabla_serie <- data.frame(
    indice = seq_along(y), fecha = fechas,
    serie_boxcox_original = as.numeric(y),
    efecto_atipicos = efecto,
    serie_boxcox_ajustada_provisional = serie_ajustada,
    stringsAsFactors = FALSE
  )
  utils::write.csv(
    tabla_serie,
    file = file.path(directorio_salida, paste0(id, "_serie_ajustada_provisional.csv")),
    row.names = FALSE, na = "", fileEncoding = "UTF-8"
  )

  saveRDS(
    list(
      estado = "ejecutada_revision_pendiente",
      fecha = Sys.time(),
      id = id,
      modelo = spec$etiqueta,
      orden = orden_real,
      variables_exogenas = nombres_xreg,
      parametros = list(
        umbral = umbral_atipicos, delta = delta_TC,
        maxit = maxit_atipicos, maxit_iloop = maxit_iloop,
        maxit_oloop = maxit_oloop, tipos = tipos_atipicos
      ),
      preflight_xreg = preflight[[id]],
      deteccion = deteccion,
      nota = paste(
        "Resultado por cofinalista para revision. No reemplaza la serie original",
        "ni constituye seleccion definitiva de atipicos."
      )
    ),
    file = file.path(directorio_salida, paste0(id, "_resultado.rds")),
    version = 3
  )

  resultados[[id]] <- list(estado = "ok", modelo = spec$etiqueta,
                           tabla = tabla, deteccion = deteccion,
                           archivo_log = archivo_log)
  resumen_ejecucion[[id]] <- data.frame(
    id = id, modelo = spec$etiqueta, estado = "OK",
    motivo = "Deteccion ejecutada; resultados pendientes de revision manual.",
    n_atipicos = nrow(tabla),
    candidatos_localizados = as.integer(deteccion$candidatos_localizados),
    candidatos_retenidos_qr = if (is.data.frame(deteccion$ajuste$candidatos_retenidos_rango)) {
      nrow(deteccion$ajuste$candidatos_retenidos_rango)
    } else NA_integer_,
    candidatos_descartados_rango = if (is.data.frame(deteccion$candidatos_descartados_rango)) {
      nrow(deteccion$candidatos_descartados_rango)
    } else as.integer(deteccion$candidatos_descartados_rango),
    tiempo_segundos = as.numeric(deteccion$tiempo_segundos),
    version_tsoutliers = as.character(deteccion$version_tsoutliers),
    stringsAsFactors = FALSE
  )
  message("Finalizado: ", spec$etiqueta, " | atipicos retenidos = ", nrow(tabla))
}

# 6. Exportar preflight, resumen y comparacion de eventos ---------------------
if (length(preflight)) {
  tabla_preflight <- do.call(rbind, preflight)
  utils::write.csv(tabla_preflight,
                   file.path(directorio_salida, "preflight_matriz_exogena.csv"),
                   row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

if (length(resumen_ejecucion)) {
  columnas_resumen <- c(
    "id", "modelo", "estado", "motivo", "n_atipicos",
    "candidatos_localizados", "candidatos_retenidos_qr",
    "candidatos_descartados_rango", "tiempo_segundos", "version_tsoutliers"
  )
  normalizar_resumen <- function(x) {
    for (nm in setdiff(columnas_resumen, names(x))) x[[nm]] <- NA
    x[, columnas_resumen, drop = FALSE]
  }
  resumen_ejecucion <- lapply(resumen_ejecucion, normalizar_resumen)
  tabla_resumen <- do.call(rbind, resumen_ejecucion)
  utils::write.csv(tabla_resumen,
                   file.path(directorio_salida, "resumen_ejecucion.csv"),
                   row.names = FALSE, na = "", fileEncoding = "UTF-8")
} else {
  tabla_resumen <- data.frame()
}

comparacion <- data.frame(
  fecha = as.Date(character()), tipo = character(), indice = integer(),
  detectado_modelo_MA = logical(), detectado_modelo_AR = logical(),
  clasificacion = character(), stringsAsFactors = FALSE
)

id_A <- "SARIMAX_1_1_1_0_0_1"
id_B <- "SARIMAX_1_1_1_1_0_0"
ok_A <- !is.null(resultados[[id_A]]) && identical(resultados[[id_A]]$estado, "ok")
ok_B <- !is.null(resultados[[id_B]]) && identical(resultados[[id_B]]$estado, "ok")

if (ok_A || ok_B) {
  tabla_A <- if (ok_A) resultados[[id_A]]$tabla else data.frame(
    fecha = as.Date(character()), tipo = character(), indice = integer())
  tabla_B <- if (ok_B) resultados[[id_B]]$tabla else data.frame(
    fecha = as.Date(character()), tipo = character(), indice = integer())
  clave_A <- if (nrow(tabla_A)) paste(tabla_A$fecha, tabla_A$tipo, sep = "|") else character(0)
  clave_B <- if (nrow(tabla_B)) paste(tabla_B$fecha, tabla_B$tipo, sep = "|") else character(0)
  claves <- sort(unique(c(clave_A, clave_B)))
  if (length(claves)) {
    partir_clave <- strsplit(claves, "\\|", fixed = FALSE)
    comparacion <- data.frame(
      fecha = as.Date(vapply(partir_clave, `[`, character(1), 1L)),
      tipo = vapply(partir_clave, `[`, character(1), 2L),
      stringsAsFactors = FALSE
    )
    comparacion$indice <- match(comparacion$fecha, fechas)
    comparacion$detectado_modelo_MA <- paste(comparacion$fecha,
                                             comparacion$tipo, sep = "|") %in% clave_A
    comparacion$detectado_modelo_AR <- paste(comparacion$fecha,
                                             comparacion$tipo, sep = "|") %in% clave_B
    comparacion$clasificacion <- if (ok_A && ok_B) {
      ifelse(comparacion$detectado_modelo_MA & comparacion$detectado_modelo_AR,
             "comun_a_ambos",
             ifelse(comparacion$detectado_modelo_MA, "solo_modelo_MA", "solo_modelo_AR"))
    } else {
      "comparacion_incompleta_un_modelo_fallo"
    }
    comparacion <- comparacion[order(comparacion$fecha, comparacion$tipo), , drop = FALSE]
  }
}

utils::write.csv(
  comparacion,
  file = file.path(directorio_salida, "comparacion_atipicos_finalistas.csv"),
  row.names = FALSE, na = "", fileEncoding = "UTF-8"
)

saveRDS(
  list(
    estado = if (all(c(ok_A, ok_B))) "dos_modelos_ejecutados" else "ejecucion_parcial_o_fallida",
    fecha = Sys.time(),
    parametros = list(
      lambda_boxcox = 0.68, periodo = periodo,
      umbral = umbral_atipicos, delta_TC = delta_TC,
      maxit = maxit_atipicos, maxit_iloop = maxit_iloop,
      maxit_oloop = maxit_oloop, tipos = tipos_atipicos
    ),
    preflight = preflight,
    resumen = tabla_resumen,
    comparacion = comparacion,
    resultados = resultados
  ),
  file = file.path(directorio_salida, "identificacion_atipicos_finalistas.rds"),
  version = 3
)

cat("\n============================================================\n")
cat("IDENTIFICACION CHEN-LIU: RESUMEN DE EJECUCION\n")
cat("============================================================\n")
if (nrow(tabla_resumen)) print(tabla_resumen, row.names = FALSE)
cat("\nDirectorio:", directorio_salida, "\n")
cat("La serie original y las caches de modelos no fueron modificadas.\n")
cat("Los eventos detectados son provisionales y requieren revision manual.\n")

if (!all(c(ok_A, ok_B))) {
  warning("No finalizaron correctamente ambos cofinalistas. Revise resumen_ejecucion.csv y los registros individuales.",
          call. = FALSE)
}
