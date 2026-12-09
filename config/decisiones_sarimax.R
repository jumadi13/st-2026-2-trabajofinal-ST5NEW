# -----------------------------------------------------------------------------
# CONFIGURACIÓN DE LAS ETAPAS 4 Y 5: IDENTIFICACIÓN Y ESTIMACIÓN SARIMAX
# Las decisiones de las etapas 0-3 no se modifican desde este archivo.
# -----------------------------------------------------------------------------

decisiones_sarimax <- list(
  # Decisiones conservadas del análisis previo.
  lambda_esperado = 0.68,
  d = 0L,
  D = c(0L, 1L),
  periodo = 7L,

  # Identificación SARIMAX sobre residuos de la regresión preliminar con xreg.
  lag_max_eacf = 4L * 7L,
  ar_max_eacf = 6L,
  ma_max_eacf = 6L,
  ventana_filas_eacf = 4L,
  ventana_columnas_eacf = 6L,
  max_x_eacf = 1L,
  numero_pares_eacf = 2L,
  max_orden_estacional = 2L,
  usar_respaldo_eacf = TRUE,

  # Control numérico de matrices.
  tolerancia_rango = 1e-9,
  alpha = 0.05,

  # Estimación y progreso.
  mostrar_progreso = TRUE,
  cada_progreso = 5L
)
