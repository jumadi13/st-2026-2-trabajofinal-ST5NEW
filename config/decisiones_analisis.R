# -----------------------------------------------------------------------------
# DECISIONES DEL ANALISIS
# Este archivo es el punto de intervencion del analista en el flujo.
# Cambie los valores solo despues de revisar las tablas de la etapa anterior.
# -----------------------------------------------------------------------------

decisiones_analisis <- list(
  # NULL: usar las esquinas no dominadas sugeridas por EACF.
  # Para intervenir manualmente, use por ejemplo:
  # pares_eacf = data.frame(p = c(0, 1), q = c(1, 1))
  pares_eacf = NULL,

  # NULL: conservar d y D sugeridos por ADF/HEGY y la lectura de ACF.
  # Se pueden fijar solo despues de revisar salidas/integracion_final.csv.
  d_final = NULL,
  D_final = NULL,

  # NULL: decidir constante/deriva segun el paso 4 de la clase 20.
  # TRUE/FALSE: imponer una decision manual, solo si d + D < 2.
  incluir_constante = NULL,

  # NULL: elegir la respuesta de intervencion con menor AICc.
  # Alternativas: "Ninguna", "Abrupta permanente", "Abrupta temporal",
  #              "Gradual permanente", "Gradual temporal".
  intervencion = NULL,

  # PRIMERA EJECUCION: dejar NULL. Se calcularan los dos finalistas y sus
  # cuatro bloques de diagnostico. Revise salidas/diagnostico_finalistas.csv.
  # SEGUNDA EJECUCION: escriba aqui el nombre exacto del modelo que eligio,
  # copiado de salidas/comparacion_modelos.csv, y vuelva a ejecutar.
  # Ejemplo: modelo_final = "SARIMA(0,1,1)(0,1,1)[7]"
  modelo_final = NULL,

  # Parametros del procedimiento Chen-Liu. El orden ARIMA queda fijo en cada
  # pasada; no se vuelve a seleccionar ni a explorar modelos durante tso().
  umbral_atipicos = 3.5,
  delta_TC = 0.7,
  maxit_atipicos = 1L,
  maxit_iloop = 4L,
  maxit_oloop = 4L
)
