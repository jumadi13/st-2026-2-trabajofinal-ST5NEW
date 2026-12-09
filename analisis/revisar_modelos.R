# -----------------------------------------------------------------------------
# Revision interactiva de candidatos SARIMA identificados por EACF.
# El menu presenta hasta cuatro modelos por tanda: dos de D=0 y dos de D=1.
# El analista selecciona UN unico SARIMA o rechaza la tanda para continuar.
# Esta fase guarda la decision; NO ejecuta TSO final ni validacion predictiva.
# Uso desde la raiz:
#   source("analisis/revisar_modelos.R")
#   source("analisis/revisar_modelos.R", echo = TRUE)
# Para reiniciar unicamente la decision interactiva desde terminal:
#   Rscript analisis/revisar_modelos.R --reiniciar-decision
# -----------------------------------------------------------------------------

argumentos_completos <- commandArgs(trailingOnly = FALSE)
archivo_script <- sub("^--file=", "", argumentos_completos[grepl("^--file=", argumentos_completos)])
if (length(archivo_script) == 1L && nzchar(archivo_script)) {
  raiz <- normalizePath(file.path(dirname(archivo_script), ".."),
                        winslash = "/", mustWork = TRUE)
} else if (file.exists(file.path(getwd(), "README.md")) && dir.exists(file.path(getwd(), "R"))) {
  raiz <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
} else {
  stop("Ejecute este archivo desde la raiz del repositorio.", call. = FALSE)
}

archivos_R <- sort(list.files(file.path(raiz, "R"), pattern = "\\.R$", full.names = TRUE))
for (f in archivos_R) sys.source(f, envir = .GlobalEnv)

leer_entrada_menu <- function(mensaje) {
  if (interactive()) return(readline(prompt = mensaje))
  cat(mensaje)
  flush.console()
  entrada <- tryCatch(readLines(con = stdin(), n = 1L, warn = FALSE),
                      error = function(e) character())
  if (!length(entrada)) "" else entrada[[1L]]
}

revision_interactiva_sarima <- function() {
  archivo_config <- file.path(raiz, "config", "decisiones_analisis.R")
  config_env <- new.env(parent = .GlobalEnv)
  sys.source(archivo_config, envir = config_env)
  decisiones <- config_env$decisiones_analisis
  archivo_datos <- file.path(raiz, "datos", "incidentes_viales_motos.xlsx")
  if (!file.exists(archivo_datos)) stop("No se encontro el archivo de datos: ", archivo_datos)

  argumentos <- commandArgs(trailingOnly = TRUE)
  reiniciar <- "--reiniciar-decision" %in% argumentos
  forzar <- "--forzar" %in% argumentos

  resultado <- ejecutar_analisis(
    archivo = archivo_datos,
    fecha_corte = NULL,
    fecha_intervencion = as.Date("2020-03-21"),
    frecuencia = 7,
    decisiones = decisiones,
    forzar = forzar
  )
  if (!identical(resultado$estado, "seleccion_pendiente")) {
    stop("La fase 0-3 debe permanecer en seleccion_pendiente. Revise config/decisiones_analisis.R.",
         call. = FALSE)
  }

  comparacion <- resultado$comparacion_modelos
  tabla <- comparacion$tabla
  requeridas <- c("modelo", "p", "d", "q", "P", "D", "Q", "AIC", "BIC", "ajuste_css_ok")
  if (!all(requeridas %in% names(tabla))) {
    stop("La tabla de candidatos no contiene todas las columnas requeridas.", call. = FALSE)
  }

  carpeta_revision <- file.path(raiz, "salidas", "revision_seleccion_sarima")
  dir.create(carpeta_revision, recursive = TRUE, showWarnings = FALSE)
  archivo_seleccion <- file.path(raiz, "salidas", "seleccion_sarima.rds")
  archivo_seleccion_csv <- file.path(raiz, "salidas", "seleccion_sarima.csv")
  archivo_historial <- file.path(carpeta_revision, "historial_seleccion.csv")
  archivo_firma_historial <- file.path(carpeta_revision, "firma_historial.rds")
  archivo_estado_revision <- file.path(carpeta_revision, "estado_revision.rds")
  archivo_estado_revision_csv <- file.path(carpeta_revision, "estado_revision.csv")

  reemplazar_archivo_seguro <- function(temporal, destino) {
    respaldo <- NULL
    if (file.exists(destino)) {
      respaldo <- tempfile(pattern = ".respaldo_revision_", tmpdir = dirname(destino),
                           fileext = paste0(".", tools::file_ext(destino)))
      if (!file.rename(destino, respaldo)) {
        stop("No se pudo respaldar el archivo anterior: ", destino, call. = FALSE)
      }
    }
    if (!file.rename(temporal, destino)) {
      if (!is.null(respaldo) && file.exists(respaldo)) {
        file.rename(respaldo, destino)
      }
      stop("No se pudo instalar el archivo actualizado: ", destino, call. = FALSE)
    }
    if (!is.null(respaldo) && file.exists(respaldo)) unlink(respaldo)
    invisible(TRUE)
  }

  guardar_rds_seguro <- function(objeto, destino) {
    temporal <- tempfile(pattern = ".cache_revision_", tmpdir = dirname(destino),
                         fileext = ".rds")
    on.exit(if (file.exists(temporal)) unlink(temporal), add = TRUE)
    saveRDS(objeto, temporal, version = 3)
    reemplazar_archivo_seguro(temporal, destino)
    invisible(TRUE)
  }

  guardar_csv_seguro <- function(objeto, destino) {
    temporal <- tempfile(pattern = ".salida_revision_", tmpdir = dirname(destino),
                         fileext = ".csv")
    on.exit(if (file.exists(temporal)) unlink(temporal), add = TRUE)
    utils::write.csv(objeto, temporal, row.names = FALSE, fileEncoding = "UTF-8")
    reemplazar_archivo_seguro(temporal, destino)
    invisible(TRUE)
  }

  tabla_firma <- tabla[, requeridas, drop = FALSE]
  tabla_firma <- tabla_firma[order(tabla_firma$D, tabla_firma$BIC, tabla_firma$AIC), , drop = FALSE]
  rownames(tabla_firma) <- NULL
  scripts_flujo <- c(
    file.path(raiz, "analisis", "ejecutar_analisis.R"),
    file.path(raiz, "analisis", "revisar_modelos.R")
  )
  scripts_flujo <- scripts_flujo[file.exists(scripts_flujo)]
  archivos_firma <- c(archivos_R, scripts_flujo)
  paquetes <- c("readxl", "forecast", "TSA", "urca", "uroot", "tsoutliers")
  versiones <- vapply(paquetes, function(pkg) {
    if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else "no instalado"
  }, character(1))
  firma_revision <- list(
    version_protocolo = 4L,
    candidatos = tabla_firma,
    md5_datos = unname(tools::md5sum(archivo_datos)),
    md5_scripts = stats::setNames(unname(tools::md5sum(archivos_firma)), basename(archivos_firma)),
    md5_config = unname(tools::md5sum(archivo_config)),
    versiones_paquetes = versiones,
    version_R = as.character(getRversion()),
    fecha_intervencion_LS = as.character(resultado$fecha_intervencion),
    frecuencia = resultado$frecuencia
  )
  # Este ajuste solo incorpora el registro explícito del cierre; no cambia la
  # estimación ni el orden de los candidatos. Se permite reutilizar la firma y
  # la caché anteriores cuando la única diferencia está en este script menú.
  firmas_revision_compatibles <- function(a, b) {
    if (identical(a, b)) return(TRUE)
    if (!is.list(a) || !is.list(b)) return(FALSE)
    a$md5_scripts <- a$md5_scripts[names(a$md5_scripts) != "revisar_modelos.R"]
    b$md5_scripts <- b$md5_scripts[names(b$md5_scripts) != "revisar_modelos.R"]
    identical(a, b)
  }

  if (reiniciar) {
    if (file.exists(archivo_seleccion)) unlink(archivo_seleccion)
    if (file.exists(archivo_seleccion_csv)) unlink(archivo_seleccion_csv)
    if (file.exists(archivo_historial)) unlink(archivo_historial)
    if (file.exists(archivo_firma_historial)) unlink(archivo_firma_historial)
    if (file.exists(archivo_estado_revision)) unlink(archivo_estado_revision)
    if (file.exists(archivo_estado_revision_csv)) unlink(archivo_estado_revision_csv)
    unlink(list.files(carpeta_revision, pattern = "^revision_lote_[0-9]+\\.rds$",
                      full.names = TRUE))
    cat("Decision interactiva reiniciada. Se conserva la cache de las etapas 0-3.\n")
  }

  if (file.exists(archivo_seleccion)) {
    seleccion_guardada <- tryCatch(readRDS(archivo_seleccion), error = function(e) NULL)
    if (is.list(seleccion_guardada) && identical(seleccion_guardada$firma_revision, firma_revision)) {
      cat("Ya existe una seleccion SARIMA aprobada para esta version del analisis:\n")
      cat("  ", seleccion_guardada$modelo, "\n", sep = "")
      cat("  D = ", seleccion_guardada$D, "\n", sep = "")
      cat("  Justificacion: ", seleccion_guardada$motivo, "\n", sep = "")
      cat("Use --reiniciar-decision solo si desea volver a abrir el menu.\n")
      return(invisible(seleccion_guardada))
    }
    warning("La seleccion guardada pertenece a otra firma; se archiva para no reutilizarla.", call. = FALSE)
    archivo_antiguo <- paste0(archivo_seleccion, ".obsoleta_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    file.rename(archivo_seleccion, archivo_antiguo)
    if (file.exists(archivo_seleccion_csv)) file.rename(
      archivo_seleccion_csv,
      paste0(archivo_seleccion_csv, ".obsoleto_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    )
  }

  historial_vacio <- data.frame(
    ronda = integer(), modelo = character(), D = integer(), criterio_inicial = character(),
    BIC = numeric(), AIC = numeric(), ajuste_ml_ok = logical(),
    raices_ok = logical(), significancia_parametros_ok = logical(),
    ljung_box_ok = logical(), normalidad_ok = logical(),
    decision = character(), motivo = character(), stringsAsFactors = FALSE
  )
  firma_previa <- if (file.exists(archivo_firma_historial)) {
    tryCatch(readRDS(archivo_firma_historial), error = function(e) NULL)
  } else NULL
  if (file.exists(archivo_historial) &&
      !firmas_revision_compatibles(firma_previa, firma_revision)) {
    nombre_respaldo <- paste0(archivo_historial, ".obsoleto_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    file.rename(archivo_historial, nombre_respaldo)
  }
  historial <- if (file.exists(archivo_historial)) {
    tryCatch(utils::read.csv(archivo_historial, stringsAsFactors = FALSE, check.names = FALSE),
             error = function(e) historial_vacio)
  } else historial_vacio
  if (!all(names(historial_vacio) %in% names(historial))) historial <- historial_vacio
  historial <- historial[, names(historial_vacio), drop = FALSE]

  guardar_historial <- function() {
    guardar_csv_seguro(historial, archivo_historial)
    guardar_rds_seguro(firma_revision, archivo_firma_historial)
    invisible(TRUE)
  }

  construir_secuencia <- function(D_i) {
    tb <- tabla[tabla$D == D_i & tabla$ajuste_css_ok &
                  is.finite(tabla$AIC) & is.finite(tabla$BIC), , drop = FALSE]
    if (!nrow(tb)) return(character())
    por_bic <- tb[order(tb$BIC, tb$AIC), , drop = FALSE]
    por_aic <- tb[order(tb$AIC, tb$BIC), , drop = FALSE]
    primero <- as.character(por_bic$modelo[1])
    segundo_aic <- as.character(por_aic$modelo[1])
    if (identical(primero, segundo_aic)) {
      segundo <- if (nrow(por_bic) >= 2L) as.character(por_bic$modelo[2]) else character()
    } else {
      segundo <- segundo_aic
    }
    c(primero, segundo, as.character(por_bic$modelo[!por_bic$modelo %in% c(primero, segundo)]))
  }

  secuencias <- list(D0 = construir_secuencia(0L), D1 = construir_secuencia(1L))
  if (!length(secuencias$D0) && !length(secuencias$D1)) {
    stop("No hay candidatos CSS validos para presentar en el menu.", call. = FALSE)
  }

  # Registrar explícitamente el estado de la revisión. Agotar los candidatos
  # después de rechazarlos todos es un cierre válido de la etapa SARIMA y no
  # debe confundirse con una revisión pausada o con un error de ejecución.
  modelos_candidatos_revision <- unique(c(secuencias$D0, secuencias$D1))
  guardar_estado_revision <- function(estado, detalle = "") {
    historial_actual <- historial[
      historial$modelo %in% modelos_candidatos_revision, , drop = FALSE
    ]
    modelos_revisados <- unique(as.character(historial_actual$modelo))
    modelos_rechazados <- unique(as.character(
      historial_actual$modelo[
        !is.na(historial_actual$decision) &
        historial_actual$decision == "Rechazado por el analista"
      ]
    ))
    n_candidatos <- length(modelos_candidatos_revision)
    n_revisados <- length(intersect(modelos_candidatos_revision, modelos_revisados))
    n_rechazados <- length(intersect(modelos_candidatos_revision, modelos_rechazados))
    n_pendientes <- n_candidatos - n_revisados

    decisiones_por_modelo <- split(
      as.character(historial_actual$decision),
      as.character(historial_actual$modelo)
    )
    todos_rechazados <- n_pendientes == 0L &&
      n_rechazados == n_candidatos &&
      length(decisiones_por_modelo) == n_candidatos &&
      all(vapply(decisiones_por_modelo, function(x) {
        length(x) > 0L && all(!is.na(x) & x == "Rechazado por el analista")
      }, logical(1)))

    estado_final <- if (identical(estado, "candidatos_agotados") && todos_rechazados) {
      "todos_rechazados"
    } else {
      estado
    }
    resumen_estado <- data.frame(
      estado = estado_final,
      n_candidatos = n_candidatos,
      n_revisados = n_revisados,
      n_rechazados = n_rechazados,
      n_pendientes = n_pendientes,
      n_rondas = if (nrow(historial_actual)) length(unique(historial_actual$ronda)) else 0L,
      fecha_actualizacion = as.character(Sys.time()),
      detalle = as.character(detalle),
      stringsAsFactors = FALSE
    )
    objeto_estado <- list(
      estado = estado_final,
      resumen = resumen_estado,
      firma_revision = firma_revision,
      modelos_candidatos = modelos_candidatos_revision,
      modelos_revisados = modelos_revisados,
      historial = historial_actual
    )
    guardar_rds_seguro(objeto_estado, archivo_estado_revision)
    guardar_csv_seguro(resumen_estado, archivo_estado_revision_csv)
    invisible(objeto_estado)
  }

  guardar_estado_revision("revision_en_curso")

  modelos_resueltos <- function() {
    unique(as.character(historial$modelo[historial$decision %in% c(
      "Rechazado por el analista", "No evaluable", "No aprobable: raices no admisibles"
    )]))
  }

  diagnosticar_candidato <- function(nombre, ronda, criterio) {
    fila <- tabla[match(nombre, tabla$modelo), , drop = FALSE]
    rama <- paste0("D", fila$D)
    xreg <- resultado$xreg_por_D[[rama]]$xreg
    ajuste <- comparacion$ajustes_ml[[nombre]]
    error_ajuste <- ""
    if (inherits(ajuste, "error")) {
      error_ajuste <- conditionMessage(ajuste)
      ajuste <- NULL
    } else if (is.null(ajuste)) {
      ajuste <- tryCatch(
        ajustar_modelo(
          serie = resultado$serie_sin_atipicos,
          p = fila$p, d = fila$d, q = fila$q,
          P = fila$P, D = fila$D, Q = fila$Q,
          periodo = resultado$frecuencia,
          xreg = xreg, metodo = "ML"
        ),
        error = function(e) {
          error_ajuste <<- conditionMessage(e)
          NULL
        }
      )
    }
    if (is.null(ajuste)) {
      salida <- data.frame(
        ronda = ronda, modelo = nombre, D = fila$D, criterio_inicial = criterio,
        BIC = fila$BIC, AIC = fila$AIC, ajuste_ml_ok = FALSE,
        raices_ok = NA, significancia_parametros_ok = NA,
        ljung_box_ok = NA, normalidad_ok = NA,
        decision = NA_character_, motivo = error_ajuste,
        stringsAsFactors = FALSE
      )
      return(list(fila = salida, ajuste = NULL, diagnostico = NULL))
    }
    dg <- tryCatch(diagnosticar_modelo(ajuste, periodo = resultado$frecuencia),
                   error = function(e) e)
    if (inherits(dg, "error")) {
      salida <- data.frame(
        ronda = ronda, modelo = nombre, D = fila$D, criterio_inicial = criterio,
        BIC = fila$BIC, AIC = fila$AIC, ajuste_ml_ok = TRUE,
        raices_ok = NA, significancia_parametros_ok = NA,
        ljung_box_ok = NA, normalidad_ok = NA,
        decision = NA_character_, motivo = conditionMessage(dg),
        stringsAsFactors = FALSE
      )
      return(list(fila = salida, ajuste = ajuste, diagnostico = NULL))
    }
    flags <- as.logical(dg$resumen$cumple)
    salida <- data.frame(
      ronda = ronda, modelo = nombre, D = fila$D, criterio_inicial = criterio,
      BIC = fila$BIC, AIC = fila$AIC, ajuste_ml_ok = TRUE,
      raices_ok = flags[1], significancia_parametros_ok = flags[2],
      ljung_box_ok = flags[3], normalidad_ok = flags[4],
      decision = NA_character_, motivo = "",
      stringsAsFactors = FALSE
    )
    list(fila = salida, ajuste = ajuste, diagnostico = dg)
  }

  guardar_detalles <- function(nombre, dg, ronda) {
    if (is.null(dg)) return(invisible(NULL))
    slug <- gsub("[^A-Za-z0-9]+", "_", nombre)
    prefijo <- file.path(carpeta_revision, sprintf("ronda_%02d_%s", ronda, slug))
    guardar <- function(x, sufijo) {
      if (!is.null(x) && NROW(x) > 0L) {
        utils::write.csv(x, paste0(prefijo, "_", sufijo, ".csv"),
                         row.names = FALSE, fileEncoding = "UTF-8")
      }
    }
    guardar(dg$resumen, "resumen")
    guardar(dg$parametros, "parametros")
    guardar(dg$acf_residuos, "acf_residuos")
    guardar(dg$ljung_box, "ljung_box")
    guardar(dg$normalidad, "normalidad")
    if (length(dg$raices$raices_AR) || length(dg$raices$raices_MA)) {
      partes <- list()
      if (length(dg$raices$raices_AR)) partes[[length(partes) + 1L]] <- data.frame(
        componente = "AR", raiz = as.character(dg$raices$raices_AR),
        modulo = dg$raices$modulos_AR, stringsAsFactors = FALSE
      )
      if (length(dg$raices$raices_MA)) partes[[length(partes) + 1L]] <- data.frame(
        componente = "MA", raiz = as.character(dg$raices$raices_MA),
        modulo = dg$raices$modulos_MA, stringsAsFactors = FALSE
      )
      guardar(do.call(rbind, partes), "raices")
    }
    invisible(NULL)
  }

  mostrar_diagnostico_candidato <- function(nombre, dg) {
    if (is.null(dg)) return(invisible(NULL))
    cat("\nDiagnostico detallado: ", nombre, "\n", sep = "")
    cat("Raices: estacionario = ", dg$raices$estacionario,
        "; invertible = ", dg$raices$invertible, "\n", sep = "")
    cat("Modulo minimo AR = ", signif(dg$raices$modulo_minimo_AR, 6),
        "; modulo minimo MA = ", signif(dg$raices$modulo_minimo_MA, 6), "\n", sep = "")
    if (nrow(dg$parametros)) {
      cat("Parametros estimados (ML):\n")
      cols <- intersect(c("parametro", "estimacion", "error_estandar",
                          "estadistico", "valor_p_aprox", "significativo_5"),
                        names(dg$parametros))
      print(dg$parametros[, cols, drop = FALSE], row.names = FALSE)
    }
    if (nrow(dg$ljung_box)) {
      cat("Ljung-Box en multiplos estacionales:\n")
      print(dg$ljung_box, row.names = FALSE)
    }
    if (NROW(dg$normalidad)) {
      cat("Normalidad residual (Jarque-Bera):\n")
      print(dg$normalidad, row.names = FALSE)
    }
    invisible(NULL)
  }

  aprobada <- NULL
  ronda <- if (nrow(historial)) max(historial$ronda, na.rm = TRUE) + 1L else 1L
  repeat {
    resueltos <- modelos_resueltos()
    pendientes_D0 <- secuencias$D0[!secuencias$D0 %in% resueltos]
    pendientes_D1 <- secuencias$D1[!secuencias$D1 %in% resueltos]
    # Prioridad de exposicion: primero el mejor BIC de D=0 y D=1; despues
    # el mejor AIC distinto de cada rama (o el siguiente BIC si coinciden).
    tanda <- c(
      if (length(pendientes_D0) >= 1L) pendientes_D0[1L],
      if (length(pendientes_D1) >= 1L) pendientes_D1[1L],
      if (length(pendientes_D0) >= 2L) pendientes_D0[2L],
      if (length(pendientes_D1) >= 2L) pendientes_D1[2L]
    )
    if (!length(tanda)) break

    tabla_tanda <- tabla[match(tanda, tabla$modelo), , drop = FALSE]
    etiquetas_criterio <- vapply(tanda, function(nombre) {
      fila <- tabla[match(nombre, tabla$modelo), , drop = FALSE]
      rama_tb <- tabla[tabla$D == fila$D & tabla$ajuste_css_ok &
                         is.finite(tabla$AIC) & is.finite(tabla$BIC), , drop = FALSE]
      mejor_bic <- as.character(rama_tb$modelo[which.min(rama_tb$BIC)])
      mejor_aic <- as.character(rama_tb$modelo[which.min(rama_tb$AIC)])
      if (identical(nombre, mejor_bic) && identical(nombre, mejor_aic)) {
        "Mejor por BIC y AIC"
      } else if (identical(nombre, mejor_bic)) {
        "Mejor por BIC (prioridad)"
      } else if (identical(nombre, mejor_aic)) {
        "Mejor por AIC"
      } else {
        "Siguiente por BIC"
      }
    }, character(1))
    nombres_tanda <- tanda
    cat("\n============================================================\n")
    cat("REVISION SARIMA | Tanda", ronda, "| hasta", length(tanda), "modelos\n")
    cat("============================================================\n")
    cat("La EACF determina (p,q): D=0 usa residuos de indicadores semanales; D=1 usa la serie con diferencia estacional.\n")
    cat("ACF/PACF restringen P/Q en los rezagos estacionales s, 2s, 3s y 4s.\n")
    cat("AIC y BIC se ordenan por separado dentro de cada D; no se comparan entre D distintos.\n\n")
    for (i in seq_along(tanda)) {
      f <- tabla_tanda[i, , drop = FALSE]
      cat(i, ") ", f$modelo, " | D=", f$D,
          " | BIC=", signif(f$BIC, 7), " | AIC=", signif(f$AIC, 7),
          " | ", etiquetas_criterio[i], "\n", sep = "")
    }

    archivo_cache_tanda <- file.path(carpeta_revision,
                                     sprintf("revision_lote_%02d.rds", ronda))
    firma_cache_tanda <- list(firma = firma_revision, modelos = nombres_tanda)
    cache_tanda <- if (file.exists(archivo_cache_tanda)) {
      tryCatch(readRDS(archivo_cache_tanda), error = function(e) NULL)
    } else NULL
    cache_compatible <- is.list(cache_tanda) &&
      is.list(cache_tanda$firma) &&
      identical(cache_tanda$firma$modelos, firma_cache_tanda$modelos) &&
      firmas_revision_compatibles(cache_tanda$firma$firma, firma_cache_tanda$firma)
    if (cache_compatible && length(cache_tanda$revisiones) == length(tanda)) {
      revisiones <- cache_tanda$revisiones
      cat("Se recuperan los ajustes ML y diagnosticos de la tanda desde la cache.\n")
    } else {
      revisiones <- lapply(seq_along(tanda), function(i) {
        diagnosticar_candidato(tanda[i], ronda, etiquetas_criterio[i])
      })
      guardar_rds_seguro(list(firma = firma_cache_tanda, revisiones = revisiones),
                         archivo_cache_tanda)
    }

    for (i in seq_along(revisiones)) {
      if (!is.null(revisiones[[i]]$diagnostico)) {
        guardar_detalles(tanda[i], revisiones[[i]]$diagnostico, ronda)
      }
    }
    tabla_revision <- do.call(rbind, lapply(revisiones, `[[`, "fila"))
    # Marcar automáticamente fallos de estimación y raíces no admisibles.
    for (i in seq_len(nrow(tabla_revision))) {
      if (!isTRUE(tabla_revision$ajuste_ml_ok[i]) || is.na(tabla_revision$raices_ok[i])) {
        tabla_revision$decision[i] <- "No evaluable"
        if (!nzchar(tabla_revision$motivo[i])) tabla_revision$motivo[i] <- "No se completo el ajuste o diagnostico ML."
      } else if (!isTRUE(tabla_revision$raices_ok[i])) {
        tabla_revision$decision[i] <- "No aprobable: raices no admisibles"
        tabla_revision$motivo[i] <- "No cumple causalidad/invertibilidad."
      }
    }
    utils::write.csv(tabla_revision,
      file.path(carpeta_revision, sprintf("revision_lote_%02d.csv", ronda)),
      row.names = FALSE, fileEncoding = "UTF-8")
    print(tabla_revision, row.names = FALSE)

    for (i in seq_along(revisiones)) {
      dg <- revisiones[[i]]$diagnostico
      if (!is.null(dg)) {
        cat("\n", tanda[i], "\n", sep = "")
        for (j in seq_len(nrow(dg$resumen))) {
          cat("  - ", dg$resumen$bloque[j], ": ", dg$resumen$estadistico[j],
              " [", if (isTRUE(dg$resumen$cumple[j])) "cumple" else "no cumple", "]\n", sep = "")
        }
        mostrar_diagnostico_candidato(tanda[i], dg)
      }
    }

    # Registrar los modelos que no se pueden aprobar para que no bloqueen la
    # secuencia y para evitar repetir estimaciones fallidas en reinicios.
    disponibles <- which(is.na(tabla_revision$decision))

    if (!length(disponibles)) {
      # La tanda completa queda registrada una sola vez antes de continuar.
      historial <- rbind(historial, tabla_revision)
      guardar_historial()
      guardar_estado_revision("revision_en_curso", "Tanda resuelta automáticamente: no había candidatos aprobables.")
      cat("\nNingun candidato de esta tanda puede aprobarse. Se continua con los siguientes candidatos.\n")
      ronda <- ronda + 1L
      next
    }

    cat("\nSeleccione un solo modelo SARIMA:\n")
    for (i in disponibles) cat("  ", i, " = aprobar ", tanda[i], "\n", sep = "")
    cat("  n = rechazar la tanda y mostrar los siguientes dos modelos de cada D\n")
    cat("  q = pausar; los resultados ML quedan guardados en cache\n")
    respuesta <- tolower(trimws(leer_entrada_menu("Seleccion (numero, n o q): ")))
    if (!nzchar(respuesta) || respuesta == "q") {
      guardar_estado_revision("revision_pausada", "El analista pausó la revisión antes de agotar los candidatos.")
      cat("Revision pausada. No se aprobo ningun modelo; la tanda puede recuperarse desde cache.\n")
      return(invisible(NULL))
    }

    if (respuesta %in% as.character(disponibles)) {
      elegido_indice <- as.integer(respuesta)
      elegido <- tanda[elegido_indice]
      fila_elegida <- tabla[match(elegido, tabla$modelo), , drop = FALSE]
      motivo <- trimws(leer_entrada_menu("Justificacion de la seleccion (obligatoria): "))
      if (!nzchar(motivo)) {
        cat("La justificacion no puede quedar vacia. La seleccion no se guarda; puede intentarlo de nuevo.\n")
        return(invisible(NULL))
      }
      for (i in seq_along(tanda)) {
        if (!is.na(tabla_revision$decision[i])) next
        tabla_revision$decision[i] <- if (i == elegido_indice) "Aprobado" else
          "No seleccionado en la tanda aprobada"
        tabla_revision$motivo[i] <- if (i == elegido_indice) motivo else
          paste("Se selecciono", elegido, "como unico SARIMA del analisis.")
      }
      historial <- rbind(historial, tabla_revision)
      guardar_historial()
      seleccion <- list(
        estado = "sarima_seleccionado",
        modelo = elegido,
        p = as.integer(fila_elegida$p), d = as.integer(fila_elegida$d),
        q = as.integer(fila_elegida$q), P = as.integer(fila_elegida$P),
        D = as.integer(fila_elegida$D), Q = as.integer(fila_elegida$Q),
        frecuencia = resultado$frecuencia,
        motivo = motivo,
        ronda = ronda,
        fecha = Sys.time(),
        fila_comparacion = fila_elegida,
        diagnostico = revisiones[[elegido_indice]]$diagnostico,
        ajuste_ml = revisiones[[elegido_indice]]$ajuste,
        firma_revision = firma_revision,
        historial = historial,
        nota = "Decision unica del analista en etapas 0-3. No se ejecuta TSO final ni validacion en esta fase."
      )
      guardar_csv_seguro(data.frame(
        modelo = elegido, p = seleccion$p, d = seleccion$d, q = seleccion$q,
        P = seleccion$P, D = seleccion$D, Q = seleccion$Q,
        frecuencia = seleccion$frecuencia, ronda = ronda,
        motivo = motivo, fecha = as.character(seleccion$fecha),
        stringsAsFactors = FALSE
      ), archivo_seleccion_csv)
      # El RDS se guarda al final: su presencia indica que la decision se completo.
      guardar_rds_seguro(seleccion, archivo_seleccion)
      guardar_estado_revision("modelo_aprobado", paste("Modelo aprobado:", elegido))
      cat("\nModelo SARIMA seleccionado y guardado: ", elegido, "\n", sep = "")
      cat("D = ", seleccion$D, ". La seleccion es unica y queda documentada.\n", sep = "")
      cat("No se ejecutaron TSO final ni validacion predictiva. Eso corresponde a las etapas posteriores.\n")
      return(invisible(seleccion))
    }

    if (respuesta == "n") {
      motivo <- trimws(leer_entrada_menu("Motivo breve del rechazo de la tanda (opcional): "))
      for (i in seq_along(tanda)) {
        if (!is.na(tabla_revision$decision[i])) next
        tabla_revision$decision[i] <- "Rechazado por el analista"
        tabla_revision$motivo[i] <- motivo
      }
      historial <- rbind(historial, tabla_revision)
      guardar_historial()
      guardar_estado_revision("revision_en_curso", paste("Tanda", ronda, "rechazada por el analista."))
      ronda <- ronda + 1L
      next
    }

    guardar_estado_revision("revision_pausada", "Entrada no reconocida; no se modificó la tanda actual.")
    cat("Opcion no reconocida. No se guarda una decision; vuelva a ejecutar el menu.\n")
    return(invisible(NULL))
  }

  estado_final <- guardar_estado_revision(
    "candidatos_agotados",
    "Se recorrieron todas las especificaciones CSS válidas de D=0 y D=1 sin aprobar un SARIMA."
  )
  cat("\nSe agotaron los candidatos CSS validos de ambas ramas. No se selecciono un SARIMA.\n")
  if (identical(estado_final$estado, "todos_rechazados")) {
    cat("Estado registrado: TODOS LOS CANDIDATOS RECHAZADOS.\n")
    cat("Modelos revisados: ", estado_final$resumen$n_revisados,
        "; rechazados: ", estado_final$resumen$n_rechazados,
        "; rondas: ", estado_final$resumen$n_rondas, ".\n", sep = "")
    cat("La etapa SARIMA queda cerrada sin modelo aprobado; el flujo puede continuar con la identificacion SARIMAX.\n")
  } else {
    cat("La revisión terminó con candidatos no aprobados automáticamente o no evaluables; consulte estado_revision.csv.\n")
  }
  cat("Revise ventanas_eacf_D0/D1.csv y origen_pares_eacf_por_D.csv; el respaldo automatico ya queda documentado.\n")
  invisible(estado_final)
}

revision_interactiva_sarima()
