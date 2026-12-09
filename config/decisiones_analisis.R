# -----------------------------------------------------------------------------
# DECISIONES DEL ANALISIS RECONSTRUIDO (ETAPAS 0-3)
# El analista conserva la decision final mediante el menu interactivo.
# -----------------------------------------------------------------------------

decisiones_analisis <- list(
  # La EACF usa primero el criterio estricto (ventana 4 x 6, maximo una X,
  # hasta dos vertices). Si una rama no tiene vertices admisibles, se activa
  # el respaldo: minimo numero de X en el triangulo, hasta dos pares; empates
  # por menor p+q, luego p y q. Esos pares quedan etiquetados como respaldo,
  # no como admisibles por el criterio estricto.
  pares_eacf = NULL,
  pares_eacf_por_D = list(),
  usar_respaldo_eacf = TRUE,

  # La evidencia regular disponible respalda d=0; se mantiene fijado.
  d_final = 0L,

  # Se estiman SIEMPRE dos ramas independientes: D=0 y D=1.
  # No fijar D_final en este archivo.
  D_final = NULL,

  # NULL: aplicar la regla estadistica documentada por separado para cada D.
  # TRUE/FALSE: imponer manualmente la decision de componente deterministico.
  incluir_constante = NULL,

  # Las intervenciones externas no se estiman en las etapas 0-3.
  # Primero se documentara la fuente y se definiran las variables en la etapa SARIMAX.
  intervencion = NULL,

  # Siempre NULL durante las etapas 0-3. El unico SARIMA se elige en el menu,
  # y la decision se guarda en salidas/seleccion_sarima.rds.
  modelo_final = NULL,

  # FALSE: omitir temporalmente Chen-Liu sin interpretar la omision como
  # ausencia de atipicos. La serie y el modelo continúan sin ajustes automáticos.
  # Cambiar a TRUE cuando se reactive y valide el detector.
  ejecutar_tso = FALSE,

  # Parametros del detector Chen-Liu; el orden ARIMA queda fijo.
  umbral_atipicos = 3.5,
  delta_TC = 0.7,
  maxit_atipicos = 1L,
  maxit_iloop = 4L,
  maxit_oloop = 4L
)
