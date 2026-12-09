# -----------------------------------------------------------------------------
# Refinamiento de los dos candidatos SARIMAX mejor posicionados en D=0.
# Compara, por separado, d=0,D=0 y d=1,D=0; depura exogenas con |t| < 2.
# No ejecuta deteccion de atipicos ni modifica las etapas 0-5 originales.
# Uso: source("analisis/ejecutar_refinamiento_sarimax.R")
#      Rscript analisis/ejecutar_refinamiento_sarimax.R
# -----------------------------------------------------------------------------

argumentos <- commandArgs(trailingOnly = FALSE)
archivo_script <- sub("^--file=", "", argumentos[grepl("^--file=", argumentos)])
if (length(archivo_script) == 1L && nzchar(archivo_script)) {
  raiz <- normalizePath(file.path(dirname(archivo_script), ".."),
                        winslash = "/", mustWork = TRUE)
} else if (file.exists(file.path(getwd(), "README.md")) && dir.exists(file.path(getwd(), "R"))) {
  raiz <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
} else {
  stop("Ejecute este archivo desde la raiz del repositorio.", call. = FALSE)
}

archivos_R <- sort(list.files(file.path(raiz, "R"), pattern = "\\.R$", full.names = TRUE))
for (archivo_R in archivos_R) sys.source(archivo_R, envir = .GlobalEnv)
sys.source(file.path(raiz, "analisis", "funciones_sarimax.R"), envir = .GlobalEnv)

paquetes <- c("forecast", "TSA")
faltantes <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltantes)) stop("Instale los paquetes requeridos: ", paste(faltantes, collapse = ", "))

archivo_base <- file.path(raiz, "salidas", "fase_etapas_0_3.rds")
archivo_cache <- file.path(raiz, "salidas", "etapas_4_5_sarimax.rds")
if (!file.exists(archivo_base) || !file.exists(archivo_cache)) {
  stop("Faltan fase_etapas_0_3.rds o etapas_4_5_sarimax.rds. Ejecute primero las etapas 0-5.")
}
base <- readRDS(archivo_base)
cache <- readRDS(archivo_cache)
resultado <- cache$resultado
if (!identical(resultado$estado, "etapas_4_5_completadas")) {
  stop("La cache no contiene resultados SARIMAX completos.")
}

# Se conservan exactamente las dos estructuras D=0 que quedaron practicamente empatadas.
modelos_objetivo <- c(
  "SARIMAX(1,0,1)(0,0,1)[7]",
  "SARIMAX(1,0,1)(1,0,0)[7]"
)
tabla_inicial <- resultado$etapa5$resumen_modelos
if (!is.data.frame(tabla_inicial) || !all(modelos_objetivo %in% tabla_inicial$modelo)) {
  stop("No se encontraron en la cache los dos candidatos D=0 especificados: ",
       paste(modelos_objetivo, collapse = " y "))
}

serie <- stats::ts(as.numeric(base$serie_sin_atipicos), frequency = as.integer(base$frecuencia))
periodo <- as.integer(base$frecuencia)
if (periodo != 7L) stop("Este refinamiento esta configurado para s=7.")
calendario <- as.matrix(base$xreg_calendario)
storage.mode(calendario) <- "double"
if (nrow(calendario) != length(serie) || is.null(colnames(calendario))) {
  stop("La matriz de calendario no esta alineada con la serie.")
}
exogenas_originales <- colnames(calendario)

# La matriz d=0,D=0 conserva la parametrizacion ya estimada en la etapa 4.
xreg_d0 <- resultado$etapa4$matrices_xreg$ramas$D0$xreg
if (is.null(xreg_d0) || !all(exogenas_originales %in% colnames(xreg_d0))) {
  stop("La matriz exogena D=0 de la cache no contiene los 15 regresores de calendario.")
}

# Para d=1,D=0 se vuelve a decidir media/deriva con la regla SW de la clase 20.
# Si SW requiere la alternativa t, se usa como referencia el ajuste D=0 del
# candidato correspondiente y se reestima esa estructura con d=1.
obtener_referencia <- function(modelo) {
  z <- resultado$etapa5$comparaciones_por_D$D0$ajustes_ml[[modelo]]
  if (is.null(z) || inherits(z, "error")) return(NULL)
  z
}

crear_xreg_d1 <- function(modelo_referencia) {
  decision <- tryCatch(
    decidir_constante(
      serie = serie, d = 1L, D = 0L, periodo = periodo,
      serie_modelo = serie, modelo_referencia = modelo_referencia,
      xreg_modelo = calendario, manual = NULL
    ),
    error = function(e) {
      structure(list(incluir = FALSE,
                     metodo = "Deriva omitida: decision SW/t no calculable",
                     estadistico = NA_real_, error_estandar = NA_real_,
                     factor_SW = NA_real_, h = periodo + 1L,
                     explicacion = conditionMessage(e)),
                clase = "decision_constante_fallback")
    }
  )
  deterministico <- crear_xreg_constante(
    n = length(serie), d = 1L, D = 0L, incluir = isTRUE(decision$incluir)
  )
  x <- combinar_xreg(calendario, deterministico)
  if (is.null(x)) stop("La matriz exogena para d=1 quedo vacia.")
  control <- seleccionar_columnas_rango_sarimax(
    diferenciar_matriz_xreg(x, d = 1L, D = 0L, periodo = periodo), tol = 1e-9
  )
  if (length(control$columnas_descartadas)) {
    x <- x[, control$columnas_retenidas, drop = FALSE]
  }
  attr(x, "decision_deriva") <- decision
  attr(x, "columnas_descartadas_rango") <- control$columnas_descartadas
  x
}

# Ajuste individual y depuracion iterativa. En cada vuelta se reestima ML;
# se retiran unicamente regresores de calendario con |t|<2. Constante/deriva
# y parametros ARMA nunca se eliminan mediante esta regla.
ajustar_y_depurar <- function(d, fila_modelo, xreg_inicial, max_iter = 16L) {
  xreg_actual <- xreg_inicial
  activos <- intersect(exogenas_originales, colnames(xreg_actual))
  deterministas <- setdiff(colnames(xreg_actual), exogenas_originales)
  historial <- list()
  ajustes <- list()
  for (iter in seq_len(max_iter)) {
    xreg_fit <- xreg_actual
    if (!ncol(xreg_fit)) xreg_fit <- NULL
    decisiones <- resultado$decisiones
    decisiones$d <- as.integer(d)
    candidatos <- data.frame(
      p = as.integer(fila_modelo$p), q = as.integer(fila_modelo$q),
      P = as.integer(fila_modelo$P), Q = as.integer(fila_modelo$Q)
    )
    cmp <- estimar_rama_sarimax(
      serie = serie, xreg = xreg_fit, candidatos = candidatos,
      D = 0L, periodo = periodo, decisiones_sarimax = decisiones
    )
    nombre <- sprintf("SARIMAX(%d,%d,%d)(%d,0,%d)[%d]",
                      fila_modelo$p, d, fila_modelo$q,
                      fila_modelo$P, fila_modelo$Q, periodo)
    dg <- cmp$diagnosticos[[nombre]]
    ajuste <- cmp$ajustes_ml[[nombre]]
    if (is.null(dg) || is.null(ajuste) || inherits(ajuste, "error")) {
      stop("No se pudo obtener ajuste ML y diagnosticos para ", nombre,
           ". Revise salidas y advertencias de estimacion.")
    }
    parametros <- dg$parametros_exogenos
    parametros <- parametros[parametros$parametro %in% activos, , drop = FALSE]
    debiles <- if (nrow(parametros)) {
      parametros$parametro[!is.finite(parametros$estadistico) |
                             abs(parametros$estadistico) < 2]
    } else character(0)
    historial[[iter]] <- data.frame(
      modelo = nombre, d = d, iteracion = iter,
      n_exogenas_antes = length(activos),
      exogenas_eliminadas = if (length(debiles)) paste(debiles, collapse = ";") else "Ninguna",
      n_exogenas_despues = length(setdiff(activos, debiles)),
      BIC_ML = if ("BIC_ML" %in% names(cmp$tabla)) cmp$tabla$BIC_ML[1] else NA_real_,
      AIC_ML = if ("AIC_ML" %in% names(cmp$tabla)) cmp$tabla$AIC_ML[1] else NA_real_,
      ljung_box_ok = isTRUE(dg$resumen$ljung_box_ok),
      ljung_box_p_minimo = dg$resumen$ljung_box_p_minimo,
      raices_ok = isTRUE(dg$resumen$raices_ok),
      jarque_bera_p = dg$resumen$jarque_bera_p,
      stringsAsFactors = FALSE
    )
    ajustes[[iter]] <- list(comparacion = cmp, diagnostico = dg,
                            parametros = dg$parametros, ajuste = ajuste,
                            xreg_nombres = colnames(xreg_fit))
    if (!length(debiles)) break
    activos <- setdiff(activos, debiles)
    conservar <- c(activos, deterministas)
    conservar <- intersect(conservar, colnames(xreg_actual))
    xreg_actual <- if (length(conservar)) xreg_actual[, conservar, drop = FALSE] else
      matrix(numeric(0), nrow = length(serie), ncol = 0L)
  }
  if (length(historial) == max_iter &&
      !identical(tail(historial, 1L)[[1]]$exogenas_eliminadas, "Ninguna")) {
    stop("Se alcanzo el max_iter de depuracion sin estabilizar los regresores de ", nombre)
  }
  list(
    modelo = nombre, d = d, D = 0L, p = fila_modelo$p, q = fila_modelo$q,
    P = fila_modelo$P, Q = fila_modelo$Q,
    historial = do.call(rbind, historial),
    ajuste_final = ajustes[[length(ajustes)]],
    exogenas_finales = activos,
    deterministas_finales = deterministas,
    decision_deriva = attr(xreg_inicial, "decision_deriva"),
    columnas_descartadas_rango = attr(xreg_inicial, "columnas_descartadas_rango")
  )
}

# Recuperar las filas de las dos estructuras y asegurar que no se altera su orden.
filas_modelo <- lapply(modelos_objetivo, function(nm) {
  z <- tabla_inicial[match(nm, tabla_inicial$modelo), , drop = FALSE]
  z
})
names(filas_modelo) <- modelos_objetivo

# Los modelos d=0 se reestiman y depuran con la misma regla que los d=1.
# Para cada candidato se usa su ajuste d=0 existente como referencia al decidir deriva.
resultados <- list()
for (nm in modelos_objetivo) {
  fila <- filas_modelo[[nm]]
  message("Refinamiento: ", nm, " con d=0,D=0.")
  resultados[[paste0("d0_", make.names(nm))]] <- ajustar_y_depurar(
    d = 0L, fila_modelo = fila, xreg_inicial = xreg_d0
  )
  referencia <- obtener_referencia(nm)
  if (is.null(referencia)) {
    referencia <- resultados[[paste0("d0_", make.names(nm))]]$ajuste_final$ajuste
  }
  xreg_d1 <- crear_xreg_d1(referencia)
  message("Refinamiento: ", nm, " con d=1,D=0.")
  resultados[[paste0("d1_", make.names(nm))]] <- ajustar_y_depurar(
    d = 1L, fila_modelo = fila, xreg_inicial = xreg_d1
  )
}

# Consolidar tablas comparables dentro de cada valor de d. No se crea un ranking
# global AIC/BIC entre d=0 y d=1: cambia la estructura de diferenciacion.
resumen <- do.call(rbind, lapply(resultados, function(z) {
  dg <- z$ajuste_final$diagnostico$resumen
  data.frame(
    modelo = z$modelo, d = z$d, D = 0L,
    n_exogenas_finales = length(z$exogenas_finales),
    exogenas_finales = if (length(z$exogenas_finales)) paste(z$exogenas_finales, collapse = "; ") else "Ninguna",
    AIC_ML = z$ajuste_final$comparacion$tabla$AIC_ML[1],
    BIC_ML = z$ajuste_final$comparacion$tabla$BIC_ML[1],
    raices_ok = dg$raices_ok,
    ljung_box_ok = dg$ljung_box_ok,
    ljung_box_p_minimo = dg$ljung_box_p_minimo,
    normalidad_ok = dg$normalidad_ok,
    jarque_bera_p = dg$jarque_bera_p,
    stringsAsFactors = FALSE
  )
}))
rownames(resumen) <- NULL

salida <- list(
  estado = "refinamiento_completado",
  fecha = Sys.time(),
  modelos_objetivo = modelos_objetivo,
  criterio_eliminacion = "Retirar regresores de calendario con |t| < 2 y reestimar iterativamente",
  diferenciacion_estacional_fijada = 0L,
  decision_deriva_d1 = lapply(resultados[grepl("^d1_", names(resultados))], `[[`, "decision_deriva"),
  resultados = resultados,
  resumen = resumen
)

carpeta <- file.path(raiz, "salidas", "refinamiento_sarimax")
dir.create(carpeta, recursive = TRUE, showWarnings = FALSE)
saveRDS(salida, file.path(carpeta, "refinamiento_sarimax.rds"), version = 3)
utils::write.csv(resumen, file.path(carpeta, "resumen_refinamiento_sarimax.csv"),
                 row.names = FALSE, fileEncoding = "UTF-8")
historial_total <- do.call(rbind, lapply(resultados, function(z) z$historial))
utils::write.csv(historial_total, file.path(carpeta, "historial_depurar_exogenas.csv"),
                 row.names = FALSE, fileEncoding = "UTF-8")
parametros_total <- do.call(rbind, lapply(resultados, function(z) {
  p <- z$ajuste_final$diagnostico$parametros
  p$modelo <- z$modelo
  p$d <- z$d
  p
}))
utils::write.csv(parametros_total, file.path(carpeta, "parametros_modelos_refinados.csv"),
                 row.names = FALSE, fileEncoding = "UTF-8")

cat("\nREFINAMIENTO SARIMAX COMPLETADO\n")
cat("D estacional fijada en 0; se evaluaron d=0 y d=1 para los dos candidatos objetivo.\n")
print(resumen, row.names = FALSE)
cat("\nArchivos guardados en salidas/refinamiento_sarimax/.\n")
cat("No se ejecutaron procedimientos de deteccion de atipicos.\n")
