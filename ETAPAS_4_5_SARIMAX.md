# Implementación de las etapas 4 y 5: SARIMAX

## Punto de partida

La ejecución comienza en `salidas/fase_etapas_0_3.rds`, generado por el flujo ya existente. No reconstruye la serie, no vuelve a estimar Box–Cox y no modifica las decisiones de integración ni la revisión SARIMA. La matriz exógena original contiene 15 variables del calendario colombiano.

Decisiones conservadas:

- Box–Cox: `lambda = 0.68`.
- Diferenciación regular: `d = 0`.
- Ramas estacionales: `D = 0` y `D = 1`, evaluadas por separado.
- Periodo estacional: `s = 7`.
- Identificación EACF: ventana triangular `4 × 6`, máximo una X para la regla estricta y hasta dos pares de respaldo si no hay vértices estrictos.
- Los criterios AIC y BIC no se comparan entre ramas D diferentes.

## Etapa 4. Matriz exógena e identificación

### Control de la matriz

`preparar_xreg_sarimax()` verifica alineación temporal, valores finitos, nombres de columnas y las 15 variables esperadas. Aplica a los regresores las mismas diferencias que se aplican a la respuesta. Después elimina columnas anuladas y dependencias lineales por un procedimiento QR incremental determinista. Para la matriz retenida calcula rango, número de condición estandarizado y correlación absoluta máxima.

La rama `D = 0` retiene los 15 indicadores de calendario. La diferencia estacional semanal de `D = 1` anula algebraicamente los seis indicadores de día de semana, porque su patrón se repite cada siete observaciones; por ello quedan nueve indicadores de festivos y eventos. Esta reducción no es una selección estadística por significancia, sino una consecuencia de la transformación aplicada. Se conserva la decisión de constante/deriva que se tomó para cada D durante la etapa 3.

### Identificación de los órdenes

Para cada D se diferencian la serie y la matriz exógena con la misma operación. Se ajusta una regresión preliminar por mínimos cuadrados con la matriz diferenciada y se extraen sus residuos. La EACF se calcula sobre esos residuos para proponer los órdenes regulares `(p,q)`. La ACF/PACF residual en los rezagos `s`, `2s`, `3s` y `4s` limita los órdenes estacionales `(P,Q)`. Se conserva la regla triangular y el criterio de respaldo definidos para la identificación previa, pero la identificación responde ahora a la dinámica que permanece después de explicar el calendario.

## Etapa 5. Estimación y diagnóstico

Cada candidato se estima por CSS mediante la función de comparación existente, utilizando una muestra común dentro de cada rama D. La fórmula del curso para los criterios es `AIC = N log(s²) + 2M` y `BIC = N log(s²) + M log(N)`, donde M incorpora los parámetros ARMA y los regresores de calendario/determinísticos.

Todos los candidatos con CSS válido se reestiman por ML. Para cada ajuste se registran:

1. AIC y BIC de ML, además de los criterios CSS.
2. Coeficientes, errores estándar y valores p aproximados; los parámetros dinámicos, regresores exógenos y componentes determinísticos se clasifican por separado.
3. Causalidad e invertibilidad mediante las raíces AR y MA.
4. ACF y PACF residuales, y número de picos significativos.
5. Ljung–Box en `s`, `2s` y `3s` (7, 14 y 21), descontando los grados de libertad ARMA.
6. Normalidad residual mediante Jarque–Bera.

La selección interactiva se encuentra en `analisis/revisar_sarimax.R`. La aprobación requiere que las raíces sean admisibles y que Ljung–Box no rechace ruido blanco en los rezagos evaluados. Los coeficientes exógenos individualmente no significativos y el rechazo de normalidad quedan visibles para el análisis, pero no son filtros automáticos independientes. No se aprueba un candidato por el mero hecho de tener el menor AIC/BIC.

## Ejecución

Desde la raíz del repositorio, una vez terminadas las etapas 0–3:

```r
source("analisis/ejecutar_sarimax.R")
```

Para recalcular únicamente las etapas 4–5 ignorando su caché:

```r
options(st5.sarimax.force = TRUE)
source("analisis/ejecutar_sarimax.R")
options(st5.sarimax.force = FALSE)
```

Desde terminal se puede usar `Rscript analisis/ejecutar_sarimax.R --forzar`. La caché de etapas 0–3 no se elimina ni se recalcula.

Una vez terminadas las estimaciones, se revisan las tandas y se registra la decisión:

```r
source("analisis/revisar_sarimax.R")
```

`n` rechaza la tanda y avanza a los siguientes candidatos; `q` pausa sin perder la revisión. Para reiniciar exclusivamente la decisión se usa `Rscript analisis/revisar_sarimax.R --reiniciar-decision`; no se repiten las estimaciones.

## Archivos generados

**Caché completa:** `salidas/etapas_4_5_sarimax.rds`.

**Etapa 4:** resumen y detalle de regresores; matrices de diseño utilizadas; coeficientes y residuos de la regresión preliminar; matrices EACF numérica y simbólica; ventanas triangulares, pares `(p,q)`, restricciones estacionales y candidatos por rama.

**Etapa 5:** tabla comparativa CSS/ML, finalistas por rama, parámetros, raíces, Ljung–Box, ACF/PACF residual y Jarque–Bera.

**Decisión:** `salidas/seleccion_sarimax.rds`, `salidas/seleccion_sarimax.csv` y bitácora en `salidas/revision_sarimax/`.

El informe principal `informe/analisis_incidentes_motocicleta.qmd` muestra los resultados guardados sin volver a estimar modelos. Se renderiza con `quarto render informe/analisis_incidentes_motocicleta.qmd --to html`.

## Alcance y cautelas

- La finalización de la etapa 5 no equivale a una certificación de capacidad predictiva; esa evaluación corresponde a la etapa 6.
- Si ninguna especificación cumple los diagnósticos mínimos, la revisión puede terminar sin modelo aprobado.
- La detección Chen–Liu no se reactiva dentro del flujo histórico de las etapas 0–3; para el estado actual se preparó un proceso independiente y controlado sobre los dos co-finalistas SARIMAX d=1,D=0.
- El uso de los indicadores de calendario no incorpora por sí solo un efecto causal de intervención.
- No se deben comparar AIC/BIC de D=0 y D=1 como si procedieran de la misma escala de verosimilitud o del mismo proceso de diferenciación.


## Actualización del refinamiento: finalistas d=1, D=0 (8-dic-2026)

El refinamiento posterior mantuvo dos especificaciones en evaluación: `SARIMAX(1,1,1)(0,0,1)[7]` y `SARIMAX(1,1,1)(1,0,0)[7]`. Ambas conservan once regresores exógenos, tienen raíces AR/MA admisibles y no rechazan los contrastes Ljung-Box en los rezagos 7, 14 y 21 al 5 %. Ambas rechazan normalidad según Jarque-Bera. Los AIC/BIC ML difieren aproximadamente 0.0017, por lo que no existe una ventaja de ajuste sustantiva que permita declarar un ganador.

La decisión vigente es mantener ambos modelos como candidatos SARIMAX para la comparación conjunta con ETS automático y el ingenuo estacional semanal. La etapa 6 ya cuenta con configuración y scripts de validación rolling-origin preparados, aunque el backtest numérico aún debe ejecutarse en el entorno R local; no se declara un ganador entre los dos SARIMAX antes de esa comparación. Se conserva `D=0`, no se incorpora deriva y se mantiene Box–Cox con `lambda = 0.68`.

El exportador `analisis/exportar_diagnosticos_refinamiento.R` fue actualizado para alinear residuos y valores ajustados usando índices temporales y fechas de `salidas/fase_etapas_0_3.rds`; no utiliza `tail()` para empatar longitudes. También valida que los residuos alineados coincidan con los del diagnóstico, exporta la tabla de raíces y genera comparaciones conjuntas de ACF/PACF, parámetros y raíces. Para regenerar los diagnósticos desde la raíz del proyecto, ejecutar:

```r
source("analisis/exportar_diagnosticos_refinamiento.R")
```

La ejecución debe finalizar sin error y generar `salidas/diagnosticos_residuales_d1/verificacion_alineacion_temporal.csv` y los archivos `*_residuos_ajustados_fecha.csv`. Los PDF que venían en el ZIP recibido no han sido reemplazados en esta entrega, porque este entorno no dispone de R/Rscript. Hasta regenerarlos, no se debe interpretar el gráfico antiguo de residuos frente a valores ajustados como una pareja temporal verificada.

La comparación completa y la justificación de la decisión se documentan en `INFORME_REVISION_FINALISTAS_SARIMAX_D1.md`.


## Identificación controlada de atípicos en los dos co-finalistas (8-dic-2026)

A partir de la decisión de mantener los dos SARIMAX como candidatos, se prepara una identificación Chen–Liu por separado para cada uno, exclusivamente como análisis de sensibilidad entre co-finalistas. No se aplica el detector a los 27 SARIMA anteriores ni a la búsqueda completa SARIMAX. La identificación utiliza la serie ya transformada con Box–Cox (`lambda = 0.68`), `s = 7`, `d = 1`, `D = 0`, sin deriva y con los mismos once regresores finales:

- `dia_lunes`, `dia_martes`, `dia_miercoles`, `dia_jueves`, `dia_viernes`, `dia_sabado`.
- `festivo_fijo`, `festivo_ley_emiliani`, `jueves_santo`, `viernes_santo`, `retorno_martes_posterior_festivo`.

El proceso se ejecuta mediante `analisis/identificar_atipicos_sarimax.R`. La configuración de la detección es AO, IO, LS y TC; umbral 3.5; `delta = 0.7`; una ronda externa (`maxit = 1`) y cuatro iteraciones internas/externas. El script verifica primero que la matriz de once regresores sea finita y de rango completo. La detección mantiene fijo el orden de cada candidato y no llama `auto.arima` ni realiza una nueva búsqueda de órdenes.

Los resultados se guardan por separado en `salidas/identificacion_atipicos_sarimax_d1/`. Se exportan eventos detectados por modelo, series ajustadas provisionales, registros, resumen de ejecución y coincidencias/diferencias entre candidatos. El script no modifica `fase_etapas_0_3.rds`, `refinamiento_sarimax.rds`, los datos originales ni la serie de entrada. Las series ajustadas se etiquetan como provisionales y no deben usarse como serie corregida definitiva hasta revisar los eventos y seleccionar posteriormente el modelo que se conservará.

La detección Chen–Liu utiliza un ajuste ML con el orden SARIMA fijo para evaluar los efectos atípicos; esto no es una búsqueda ni una reestimación para comparar modelos, sino parte del propio procedimiento de identificación. El filtro QR personalizado de la implementación actual controla el rango de la matriz conjunta de regresores de calendario y efectos atípicos después de aplicar las diferencias del modelo y antes del ajuste en-masse. Dado el antecedente de problemas numéricos, la ejecución local debe revisarse con especial atención: el código de esta entrega se preparó y auditó estáticamente, pero no se ejecutó en este entorno porque no dispone de R/Rscript.

Desde la raíz del repositorio:

```r
source("analisis/identificar_atipicos_sarimax.R")
```

No se debe cambiar `ejecutar_tso = FALSE` en `config/decisiones_analisis.R`: ese indicador pertenece al flujo histórico de las etapas 0–3. El nuevo script es independiente y usa únicamente los dos co-finalistas SARIMAX.
