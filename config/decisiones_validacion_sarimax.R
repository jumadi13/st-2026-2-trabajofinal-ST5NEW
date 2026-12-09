# -----------------------------------------------------------------------------
# Protocolo fijo de validación predictiva de cuatro candidatos.
# No selecciona órdenes ni vuelve a estimar las etapas 0-5 a muestra completa.
# -----------------------------------------------------------------------------

decisiones_validacion_sarimax <- list(
  # Perfil Box-Cox: se recalcula en cada origen usando solo su entrenamiento.
  boxcox_perfil = list(
    p_aux = 4L,
    p_sens = 4L,
    lambda_limites = c(-1, 2),
    paso_lambda = 0.10
  ),
  periodo = 7L,
  fecha_intervencion = as.Date("2020-03-21"),

  # Tres bloques no contiguos de 25 orígenes; cada origen pronostica 14 días.
  fecha_inicio_bloque_pre = as.Date("2019-11-01"),
  origenes_por_bloque = 25L,
  horizonte = 14L,

  # Sensibilidad del mecanismo de entrenamiento.
  minimo_entrenamiento = 730L,
  ventana_deslizante = 730L,
  n_workers = 2L,

  # Candidatos fijados antes de esta evaluación.
  modelos_sarimax = c(
    "SARIMAX(1,1,1)(0,0,1)[7]",
    "SARIMAX(1,1,1)(1,0,0)[7]"
  ),
  modelos_referencia = c("ETS", "Ingenuo estacional"),

  # Las 11 variables exógenas finales de calendario.
  exogenas = c(
    "dia_lunes", "dia_martes", "dia_miercoles", "dia_jueves",
    "dia_viernes", "dia_sabado", "festivo_fijo", "festivo_ley_emiliani",
    "jueves_santo", "viernes_santo", "retorno_martes_posterior_festivo"
  ),

  # Niveles nominales de intervalos para evaluación empírica.
  niveles_intervalo = c(80, 95),

  # Pérdida cuadrática para DM-HLN; ajuste Holm en cada bloque/ventana.
  perdida_DM = "cuadratica",
  correccion_DM = "HLN-HAC",
  ajuste_multiplicidad = "Holm",

  # Los resultados reales se evalúan contra los conteos observados originales.
  evaluar_en_escala_original = TRUE,
  detectar_atipicos_en_cada_origen = TRUE,
  fallos_TSO_excluyen_origen_comun = TRUE
)
