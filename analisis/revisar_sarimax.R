# -----------------------------------------------------------------------------
# Revisión interactiva de especificaciones SARIMAX (etapa 5).
# Consume exclusivamente la caché generada por ejecutar_sarimax.R; no vuelve
# a estimar candidatos. Ordena AIC/BIC dentro de cada rama D por separado.
# Para aprobar exige raíces admisibles y no rechazar ruido blanco en Ljung-Box.
# La significancia individual de regresores exógenos y Jarque-Bera se presentan
# como evidencia diagnóstica, pero no son filtros automáticos aislados.
# Uso: source("analisis/revisar_sarimax.R")
#      Rscript analisis/revisar_sarimax.R [--reiniciar-decision]
# -----------------------------------------------------------------------------

argumentos_completos <- commandArgs(trailingOnly = FALSE)
archivo_script <- sub("^--file=", "", argumentos_completos[grepl("^--file=", argumentos_completos)])
if (length(archivo_script) == 1L && nzchar(archivo_script)) {
  raiz <- normalizePath(file.path(dirname(archivo_script), ".."),
                        winslash = "/", mustWork = TRUE)
} else if (file.exists(file.path(getwd(), "README.md")) && dir.exists(file.path(getwd(), "R"))) {
  raiz <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
} else {
  stop("Ejecute este archivo desde la raíz del repositorio.", call. = FALSE)
}

archivo_cache <- file.path(raiz, "salidas", "etapas_4_5_sarimax.rds")
if (!file.exists(archivo_cache)) {
  stop("No existe la caché SARIMAX. Ejecute primero source(\"analisis/ejecutar_sarimax.R\").",
       call. = FALSE)
}
cache <- readRDS(archivo_cache)
resultado <- cache$resultado
if (!is.list(resultado) || !identical(resultado$estado, "etapas_4_5_completadas")) {
  stop("La caché no contiene resultados completos de las etapas 4 y 5.", call. = FALSE)
}

tabla <- resultado$etapa5$resumen_modelos
requeridas <- c(
  "modelo", "p", "d", "q", "P", "D", "Q", "AIC", "BIC",
  "AIC_ML", "BIC_ML", "ajuste_css_ok", "ajuste_ml_ok", "raices_ok",
  "significancia_dinamicos_ok", "n_parametros_dinamicos_significativos",
  "n_parametros_dinamicos", "n_regresores_exogenos_significativos",
  "n_regresores_exogenos", "ljung_box_ok", "ljung_box_p_minimo",
  "normalidad_ok", "jarque_bera_p", "n_picos_acf", "n_picos_pacf"
)
if (!is.data.frame(tabla) || !all(requeridas %in% names(tabla))) {
  stop("La tabla SARIMAX no contiene todas las columnas necesarias para revisión.",
       call. = FALSE)
}

# Solo se ordenan modelos con criterios CSS calculables. Los fallos ML y los
# diagnósticos no admisibles se registran como no evaluables/no aprobables.
tabla <- tabla[
  tabla$ajuste_css_ok %in% TRUE & is.finite(tabla$AIC) & is.finite(tabla$BIC),
  , drop = FALSE
]
if (!nrow(tabla)) {
  stop("No hay candidatos SARIMAX con criterios CSS finitos para revisar.", call. = FALSE)
}

carpeta_revision <- file.path(raiz, "salidas", "revision_sarimax")
dir.create(carpeta_revision, recursive = TRUE, showWarnings = FALSE)
archivo_historial <- file.path(carpeta_revision, "historial_revision.csv")
archivo_estado <- file.path(carpeta_revision, "estado_revision.rds")
archivo_estado_csv <- file.path(carpeta_revision, "estado_revision.csv")
archivo_seleccion <- file.path(raiz, "salidas", "seleccion_sarimax.rds")
archivo_seleccion_csv <- file.path(raiz, "salidas", "seleccion_sarimax.csv")

argumentos <- commandArgs(trailingOnly = TRUE)
reiniciar <- "--reiniciar-decision" %in% argumentos
firma_revision <- list(
  version = 1L,
  md5_cache = unname(tools::md5sum(archivo_cache)),
  md5_script = unname(tools::md5sum(file.path(raiz, "analisis", "revisar_sarimax.R"))),
  version_R = as.character(getRversion())
)

leer_entrada_menu <- function(mensaje) {
  if (interactive()) return(readline(prompt = mensaje))
  cat(mensaje)
  flush.console()
  entrada <- tryCatch(readLines(con = stdin(), n = 1L, warn = FALSE),
                      error = function(e) character())
  if (!length(entrada)) "" else entrada[[1L]]
}

reemplazar_archivo <- function(temporal, destino) {
  respaldo <- NULL
  if (file.exists(destino)) {
    respaldo <- tempfile(pattern = ".respaldo_sarimax_", tmpdir = dirname(destino),
                         fileext = paste0(".", tools::file_ext(destino)))
    if (!file.rename(destino, respaldo)) {
      stop("No se pudo respaldar el archivo anterior: ", destino, call. = FALSE)
    }
  }
  if (!file.rename(temporal, destino)) {
    if (!is.null(respaldo) && file.exists(respaldo)) file.rename(respaldo, destino)
    stop("No se pudo instalar el archivo actualizado: ", destino, call. = FALSE)
  }
  if (!is.null(respaldo) && file.exists(respaldo)) unlink(respaldo)
  invisible(TRUE)
}

guardar_rds <- function(objeto, destino) {
  temporal <- tempfile(pattern = ".temporal_sarimax_", tmpdir = dirname(destino), fileext = ".rds")
  on.exit(if (file.exists(temporal)) unlink(temporal), add = TRUE)
  saveRDS(objeto, temporal, version = 3)
  reemplazar_archivo(temporal, destino)
  invisible(TRUE)
}

guardar_csv <- function(objeto, destino) {
  temporal <- tempfile(pattern = ".temporal_sarimax_", tmpdir = dirname(destino), fileext = ".csv")
  on.exit(if (file.exists(temporal)) unlink(temporal), add = TRUE)
  utils::write.csv(objeto, temporal, row.names = FALSE, fileEncoding = "UTF-8")
  reemplazar_archivo(temporal, destino)
  invisible(TRUE)
}

if (reiniciar) {
  archivos <- c(archivo_historial, archivo_estado, archivo_estado_csv,
                archivo_seleccion, archivo_seleccion_csv)
  unlink(archivos[file.exists(archivos)])
  cat("Decisión interactiva SARIMAX reiniciada. La estimación y su caché se conservan.\n")
}

seleccion_previa_vigente <- FALSE
if (file.exists(archivo_seleccion)) {
  seleccion_previa <- tryCatch(readRDS(archivo_seleccion), error = function(e) NULL)
  if (is.list(seleccion_previa) && identical(seleccion_previa$firma_revision, firma_revision)) {
    seleccion_previa_vigente <- TRUE
    cat("Ya existe una especificación SARIMAX aprobada: ", seleccion_previa$modelo, "\n", sep = "")
    cat("D = ", seleccion_previa$D, " | Justificación: ", seleccion_previa$motivo, "\n", sep = "")
    cat("Use --reiniciar-decision si desea abrir de nuevo la revisión.\n")
    invisible(seleccion_previa)
  } else {
    nombre_antiguo <- paste0(archivo_seleccion, ".obsoleta_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    file.rename(archivo_seleccion, nombre_antiguo)
    if (file.exists(archivo_seleccion_csv)) {
      file.rename(archivo_seleccion_csv,
                  paste0(archivo_seleccion_csv, ".obsoleto_", format(Sys.time(), "%Y%m%d_%H%M%S")))
    }
  }
}

if (!seleccion_previa_vigente) {
# Construcción de secuencias por rama: primero el mejor BIC y el mejor AIC
# (si coinciden, se añade el siguiente por BIC); después sigue el resto por BIC.
construir_secuencia <- function(D_i) {
  tb <- tabla[tabla$D == D_i, , drop = FALSE]
  if (!nrow(tb)) return(character())
  por_bic <- tb[order(tb$BIC, tb$AIC), , drop = FALSE]
  por_aic <- tb[order(tb$AIC, tb$BIC), , drop = FALSE]
  primero <- as.character(por_bic$modelo[1])
  segundo_aic <- as.character(por_aic$modelo[1])
  segundo <- if (identical(primero, segundo_aic) && nrow(por_bic) >= 2L) {
    as.character(por_bic$modelo[2])
  } else if (!identical(primero, segundo_aic)) segundo_aic else character()
  c(primero, segundo,
    as.character(por_bic$modelo[!por_bic$modelo %in% c(primero, segundo)]))
}
secuencias <- list(D0 = construir_secuencia(0L), D1 = construir_secuencia(1L))
modelos_candidatos <- unique(c(secuencias$D0, secuencias$D1))

historial_vacio <- data.frame(
  ronda = integer(), modelo = character(), D = integer(),
  criterio_inicial = character(), BIC_CSS = numeric(), AIC_CSS = numeric(),
  BIC_ML = numeric(), AIC_ML = numeric(), ajuste_ml_ok = logical(),
  raices_ok = logical(), significancia_dinamicos_ok = logical(),
  n_exogenos_significativos = integer(), n_exogenos = integer(),
  ljung_box_ok = logical(), ljung_box_p_minimo = numeric(),
  normalidad_ok = logical(), jarque_bera_p = numeric(),
  decision = character(), motivo = character(), stringsAsFactors = FALSE
)

historial <- historial_vacio
if (file.exists(archivo_historial)) {
  previo <- tryCatch(utils::read.csv(archivo_historial, stringsAsFactors = FALSE,
                                     check.names = FALSE), error = function(e) NULL)
  archivo_firma <- file.path(carpeta_revision, "firma_revision.rds")
  firma_previa <- if (file.exists(archivo_firma)) tryCatch(readRDS(archivo_firma),
                                                           error = function(e) NULL) else NULL
  if (is.list(firma_previa) && identical(firma_previa, firma_revision) &&
      is.data.frame(previo) && all(names(historial_vacio) %in% names(previo))) {
    historial <- previo[, names(historial_vacio), drop = FALSE]
  } else {
    nombre_antiguo <- paste0(archivo_historial, ".obsoleto_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    file.rename(archivo_historial, nombre_antiguo)
  }
}

guardar_historial <- function() {
  guardar_csv(historial, archivo_historial)
  guardar_rds(firma_revision, file.path(carpeta_revision, "firma_revision.rds"))
}

guardar_estado <- function(estado, detalle = "") {
  revisados <- unique(as.character(historial$modelo))
  rechazados <- unique(as.character(historial$modelo[historial$decision == "Rechazado por el analista"]))
  n_candidatos <- length(modelos_candidatos)
  n_revisados <- length(intersect(modelos_candidatos, revisados))
  n_rechazados <- length(intersect(modelos_candidatos, rechazados))
  n_pendientes <- n_candidatos - n_revisados
  todos_rechazados <- n_candidatos > 0L && n_pendientes == 0L && n_rechazados == n_candidatos
  estado_final <- if (identical(estado, "candidatos_agotados") && todos_rechazados) {
    "todos_rechazados"
  } else estado
  resumen <- data.frame(
    estado = estado_final, n_candidatos = n_candidatos,
    n_revisados = n_revisados, n_rechazados = n_rechazados,
    n_pendientes = n_pendientes,
    n_rondas = if (nrow(historial)) length(unique(historial$ronda)) else 0L,
    fecha_actualizacion = as.character(Sys.time()), detalle = detalle,
    stringsAsFactors = FALSE
  )
  objeto <- list(
    estado = estado_final, resumen = resumen, firma_revision = firma_revision,
    modelos_candidatos = modelos_candidatos, historial = historial
  )
  guardar_rds(objeto, archivo_estado)
  guardar_csv(resumen, archivo_estado_csv)
  invisible(objeto)
}

modelos_resueltos <- function() unique(as.character(historial$modelo))

obtener_diagnostico <- function(fila) {
  rama <- paste0("D", as.integer(fila$D))
  cmp <- resultado$etapa5$comparaciones_por_D[[rama]]
  list(
    ajuste = cmp$ajustes_ml[[as.character(fila$modelo)]],
    diagnostico = cmp$diagnosticos[[as.character(fila$modelo)]]
  )
}

construir_fila_revision <- function(fila, ronda, criterio) {
  listo <- obtener_diagnostico(fila)
  dg <- listo$diagnostico
  ajuste_ok <- isTRUE(fila$ajuste_ml_ok) && !is.null(listo$ajuste) && !is.null(dg)
  raices_ok <- if (ajuste_ok) isTRUE(fila$raices_ok) else NA
  ljung_ok <- if (ajuste_ok) isTRUE(fila$ljung_box_ok) else NA
  decision <- NA_character_
  motivo <- ""
  if (!ajuste_ok) {
    decision <- "No evaluable"
    motivo <- if (!is.null(fila$error_ml) && nzchar(as.character(fila$error_ml))) {
      as.character(fila$error_ml)
    } else "No se obtuvo ajuste ML y diagnóstico completo."
  } else if (!raices_ok) {
    decision <- "No aprobable: raíces no admisibles"
    motivo <- "El modelo no cumple causalidad y/o invertibilidad."
  } else if (!ljung_ok) {
    decision <- "No aprobable: autocorrelación residual"
    motivo <- "Ljung-Box rechaza ruido blanco en al menos uno de los rezagos semanales evaluados, o no fue calculable."
  }
  data.frame(
    ronda = ronda, modelo = as.character(fila$modelo), D = as.integer(fila$D),
    criterio_inicial = criterio,
    BIC_CSS = as.numeric(fila$BIC), AIC_CSS = as.numeric(fila$AIC),
    BIC_ML = as.numeric(fila$BIC_ML), AIC_ML = as.numeric(fila$AIC_ML),
    ajuste_ml_ok = ajuste_ok, raices_ok = raices_ok,
    significancia_dinamicos_ok = if (ajuste_ok) isTRUE(fila$significancia_dinamicos_ok) else NA,
    n_exogenos_significativos = if (ajuste_ok) as.integer(fila$n_regresores_exogenos_significativos) else NA_integer_,
    n_exogenos = if (ajuste_ok) as.integer(fila$n_regresores_exogenos) else NA_integer_,
    ljung_box_ok = ljung_ok,
    ljung_box_p_minimo = if (ajuste_ok) as.numeric(fila$ljung_box_p_minimo) else NA_real_,
    normalidad_ok = if (ajuste_ok) isTRUE(fila$normalidad_ok) else NA,
    jarque_bera_p = if (ajuste_ok) as.numeric(fila$jarque_bera_p) else NA_real_,
    decision = decision, motivo = motivo, stringsAsFactors = FALSE
  )
}

ronda <- if (nrow(historial)) max(historial$ronda, na.rm = TRUE) + 1L else 1L
repeat {
  resueltos <- modelos_resueltos()
  pendientes_D0 <- secuencias$D0[!secuencias$D0 %in% resueltos]
  pendientes_D1 <- secuencias$D1[!secuencias$D1 %in% resueltos]
  tanda <- unique(c(
    if (length(pendientes_D0) >= 1L) pendientes_D0[1L],
    if (length(pendientes_D1) >= 1L) pendientes_D1[1L],
    if (length(pendientes_D0) >= 2L) pendientes_D0[2L],
    if (length(pendientes_D1) >= 2L) pendientes_D1[2L]
  ))
  if (!length(tanda)) break

  filas_tanda <- tabla[match(tanda, tabla$modelo), , drop = FALSE]
  criterios <- vapply(tanda, function(nombre) {
    f <- tabla[match(nombre, tabla$modelo), , drop = FALSE]
    rama <- tabla[tabla$D == f$D, , drop = FALSE]
    mejor_bic <- as.character(rama$modelo[which.min(rama$BIC)])
    mejor_aic <- as.character(rama$modelo[which.min(rama$AIC)])
    if (identical(nombre, mejor_bic) && identical(nombre, mejor_aic)) "BIC y AIC mínimos" else
      if (identical(nombre, mejor_bic)) "BIC mínimo" else
        if (identical(nombre, mejor_aic)) "AIC mínimo" else "Siguiente por BIC"
  }, character(1))

  cat("\n============================================================\n")
  cat("REVISIÓN SARIMAX | Tanda ", ronda, " | hasta ", length(tanda), " modelos\n", sep = "")
  cat("============================================================\n")
  cat("AIC/BIC se ordenan dentro de cada D; no se comparan entre D=0 y D=1.\n")
  revisiones <- lapply(seq_along(tanda), function(i) {
    construir_fila_revision(filas_tanda[i, , drop = FALSE], ronda, criterios[i])
  })
  tabla_revision <- do.call(rbind, revisiones)
  for (i in seq_len(nrow(tabla_revision))) {
    r <- tabla_revision[i, , drop = FALSE]
    cat(i, ") ", r$modelo, " | D=", r$D,
        " | BIC CSS=", signif(r$BIC_CSS, 6),
        " | AIC CSS=", signif(r$AIC_CSS, 6),
        " | BIC ML=", signif(r$BIC_ML, 6),
        " | AIC ML=", signif(r$AIC_ML, 6),
        " | raíces=", if (isTRUE(r$raices_ok)) "OK" else "No admisibles",
        " | Ljung-Box=", if (isTRUE(r$ljung_box_ok)) "OK" else "No supera",
        " | exógenos significativos=", r$n_exogenos_significativos, "/", r$n_exogenos,
        " | JB p=", signif(r$jarque_bera_p, 4),
        " | ", criterios[i], "\n", sep = "")
  }

  disponibles <- which(is.na(tabla_revision$decision))
  if (!length(disponibles)) {
    historial <- rbind(historial, tabla_revision)
    guardar_historial()
    guardar_estado("revision_en_curso", "La tanda no contenía modelos que cumplieran raíces y Ljung-Box.")
    cat("Ningún modelo de esta tanda cumple los requisitos mínimos de aprobación. Se continúa.\n")
    ronda <- ronda + 1L
    next
  }

  cat("\nSeleccione un modelo SARIMAX para dejarlo como candidato de validación:\n")
  for (i in disponibles) cat("  ", i, " = aprobar ", tanda[i], "\n", sep = "")
  cat("  n = rechazar la tanda y continuar con los siguientes candidatos\n")
  cat("  q = pausar y conservar la revisión\n")
  respuesta <- tolower(trimws(leer_entrada_menu("Selección (número, n o q): ")))
  if (!nzchar(respuesta) || respuesta == "q") {
    guardar_estado("revision_pausada", "El analista pausó la revisión sin aprobar un modelo.")
    cat("Revisión pausada. No se aprobó ningún SARIMAX.\n")
    break
  }

  if (respuesta %in% as.character(disponibles)) {
    indice <- as.integer(respuesta)
    elegido <- tanda[indice]
    motivo <- trimws(leer_entrada_menu("Justificación de la selección (obligatoria): "))
    if (!nzchar(motivo)) {
      cat("La justificación no puede quedar vacía. No se guardó la decisión; vuelva a ejecutar.\n")
      guardar_estado("revision_pausada", "Faltó la justificación obligatoria de la selección.")
      break
    }
    for (i in seq_len(nrow(tabla_revision))) {
      if (!is.na(tabla_revision$decision[i])) next
      tabla_revision$decision[i] <- if (i == indice) "Aprobado" else
        "No seleccionado en la tanda aprobada"
      tabla_revision$motivo[i] <- if (i == indice) motivo else
        paste("Se aprobó", elegido, "como especificación única para validación.")
    }
    historial <- rbind(historial, tabla_revision)
    guardar_historial()
    fila_elegida <- tabla[match(elegido, tabla$modelo), , drop = FALSE]
    objetos <- obtener_diagnostico(fila_elegida)
    seleccion <- list(
      estado = "sarimax_seleccionado", modelo = elegido,
      p = as.integer(fila_elegida$p), d = as.integer(fila_elegida$d),
      q = as.integer(fila_elegida$q), P = as.integer(fila_elegida$P),
      D = as.integer(fila_elegida$D), Q = as.integer(fila_elegida$Q),
      periodo = as.integer(resultado$periodo), motivo = motivo,
      ronda = ronda, fecha = Sys.time(), fila_comparacion = fila_elegida,
      ajuste_ml = objetos$ajuste, diagnostico = objetos$diagnostico,
      firma_revision = firma_revision, historial = historial,
      nota = paste("Especificación revisada en etapa 5. La selección no implica",
                   "validación predictiva; debe evaluarse en la etapa 6.")
    )
    # El CSV se escribe primero; el RDS queda como marcador final de aprobación.
    guardar_csv(data.frame(
      modelo = elegido, p = seleccion$p, d = seleccion$d, q = seleccion$q,
      P = seleccion$P, D = seleccion$D, Q = seleccion$Q,
      periodo = seleccion$periodo, ronda = ronda,
      motivo = motivo, fecha = as.character(seleccion$fecha),
      stringsAsFactors = FALSE
    ), archivo_seleccion_csv)
    guardar_rds(seleccion, archivo_seleccion)
    guardar_estado("modelo_aprobado", paste("Especificación SARIMAX aprobada:", elegido))
    cat("\nEspecificación SARIMAX guardada: ", elegido, "\n", sep = "")
    cat("La etapa 6 deberá comprobar su desempeño fuera de muestra.\n")
    break
  }

  if (respuesta == "n") {
    motivo <- trimws(leer_entrada_menu("Motivo breve del rechazo de la tanda (opcional): "))
    for (i in seq_len(nrow(tabla_revision))) {
      if (is.na(tabla_revision$decision[i])) {
        tabla_revision$decision[i] <- "Rechazado por el analista"
        tabla_revision$motivo[i] <- motivo
      }
    }
    historial <- rbind(historial, tabla_revision)
    guardar_historial()
    guardar_estado("revision_en_curso", paste("Tanda", ronda, "rechazada por el analista."))
    ronda <- ronda + 1L
    next
  }

  guardar_estado("revision_pausada", "Entrada no reconocida; no se modificó la tanda.")
  cat("Opción no reconocida. Vuelva a ejecutar la revisión.\n")
  break
}

if (!file.exists(archivo_seleccion)) {
  resueltos <- modelos_resueltos()
  if (length(setdiff(modelos_candidatos, resueltos)) == 0L) {
    estado_final <- guardar_estado("candidatos_agotados",
      "Se agotaron todos los candidatos CSS válidos sin aprobar un SARIMAX.")
    cat("\nSe agotaron los candidatos SARIMAX sin aprobación. Estado: ",
        estado_final$estado, ".\n", sep = "")
    cat("Consulte salidas/revision_sarimax/historial_revision.csv para el detalle.\n")
  }
}

invisible(if (file.exists(archivo_estado)) readRDS(archivo_estado) else NULL)
}
