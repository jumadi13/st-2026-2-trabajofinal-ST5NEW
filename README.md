# Análisis de la serie diaria de incidentes viales de motocicleta

Repositorio de análisis de la serie diaria de incidentes viales de motocicleta, con identificación SARIMA, estimación SARIMAX con calendario colombiano y validación predictiva fuera de muestra. La etapa 6 se ejecutó localmente con 75 orígenes, horizonte de 14 días, dos ventanas y cuatro candidatos; las salidas y una lectura de resultados están incorporadas en el informe Quarto. La validación es numéricamente completa, pero mantiene abierta la justificación o reestimación por origen de `lambda = 0.68`.

## Estructura

```text
.
├── datos/                 Datos originales
├── R/                     Lectura, transformación, calendario, integración,
│                          identificación, estimación, diagnóstico y caché
├── analisis/              Ejecución, revisión SARIMA/SARIMAX y validación predictiva
├── config/                Decisiones explícitas del análisis
├── informe/               Documento Quarto principal y bibliografía
├── figs/                  Figuras generadas en la reconstrucción
└── salidas/               Tablas, registros, decisiones y objetos reproducibles
    └── historico_pre_reconstruccion/  Respaldo de resultados anteriores; no se reutiliza
```

## Requisitos

Se necesita R y Quarto. Instale los paquetes utilizados por el análisis:

```r
install.packages(c(
  "readxl", "forecast", "urca", "uroot", "tsoutliers", "TSA",
  "knitr", "ggplot2", "moments"
))
```

La prueba HEGY semanal requiere una versión de `uroot` que admita periodos estacionales impares. El proyecto utiliza rutas relativas.

## Etapas 0–3: preparación, integración e identificación SARIMA

La reconstrucción conserva la arquitectura del proyecto, el flujo de funciones, el menú interactivo y el sistema de caché. Los resultados anteriores se guardaron en `salidas/historico_pre_reconstruccion/` y no se utilizan para seleccionar ni estimar los nuevos modelos. La configuración deja `modelo_final = NULL`, por lo que el SARIMA anteriormente aprobado no se carga.

### Datos y calendario

`R/00_lectura.R` vuelve a leer los datos originales, depura las combinaciones repetidas de radicado y fecha y reconstruye la serie diaria, incluyendo los días con cero incidentes.

`R/02_calendario_colombia.R` genera el calendario nacional colombiano a partir de los festivos previstos en la Ley 51 de 1983. Incluye festivos fijos, festivos trasladables, Jueves y Viernes Santo, fechas móviles calculadas desde Pascua, indicadores de días de semana, puentes y vísperas de Navidad y Año Nuevo. La matriz de 15 regresores se conserva para la fase SARIMAX. Los ajustes SARIMA de referencia de esta fase no la incorporan. La prueba F de los seis indicadores semanales se reporta como exploratoria y deberá confirmarse con errores ARIMA en la estimación SARIMAX. El 21-mar-2020 se documenta como el primer día calendario completo de la Cuarentena por la Vida en Medellín y Antioquia. En los modelos SARIMAX se representa como una intervención de cambio de nivel (LS), sin atribuir causalidad exclusiva a partir del ajuste estadístico.

Fuente normativa para el calendario: [Ley 51 de 1983, Gestor Normativo de Función Pública](https://www.funcionpublica.gov.co/eva/gestornormativo/norma.php?i=4954). La ley establece los festivos nacionales y las reglas para trasladar determinadas festividades al lunes siguiente.

### Transformación e integración

Se conserva el procedimiento existente de Box–Cox. La decisión de diferenciación regular queda fijada en `d = 0`, según la decisión metodológica acordada. El procedimiento y la regla de selección de Box–Cox se mantienen sin cambios; el parámetro fijado para el trabajo posterior es `lambda = 0.68`. Para la estacionalidad semanal se estudian dos ramas independientes:

- `D = 0`: sin diferencia estacional.
- `D = 1`: una diferencia estacional de periodo siete.

HEGY y la persistencia de ACF/PACF se documentan como evidencia; ninguna de las dos alternativas se descarta automáticamente antes de revisar los modelos.

### Identificación EACF y candidatos

La EACF determina los pares regulares `(p,q)` primero con la regla estricta acordada en clase: ventanas de `4 × 6` celdas con un máximo de una `X`, conservando hasta dos vértices admisibles. Para evitar detener todo el flujo cuando una rama no presenta ningún vértice estricto, está activado un segundo criterio explícito: seleccionar hasta dos vértices con el menor número de `X` dentro del triángulo; los empates se resuelven por menor `p+q`, luego `p` y `q`. Estos pares se etiquetan como respaldo exploratorio, no como admisibles por la regla estricta, y quedan identificados en `origen_pares_eacf_por_D.csv` y `ventanas_eacf_D0.csv` / `ventanas_eacf_D1.csv`. Se utiliza una matriz EACF de órdenes máximos `6 × 6` para mantener el tamaño de búsqueda contenido. Para que la EACF no confunda la estacionalidad semanal fija con dependencia ARMA, en la rama `D = 0` se calcula sobre los residuos de una regresión con seis indicadores de día de semana. En la rama `D = 1`, la diferencia estacional elimina ese patrón determinístico antes de la EACF.

La rejilla estacional `(P,Q)` se restringe mediante las señales de ACF/PACF en los rezagos `s`, `2s`, `3s` y `4s`, con un máximo de orden dos; para esa restricción se utiliza la serie de cada rama antes de retirar las medias semanales, de modo que la señal estacional que debe representar el SARIMA no se pierda. La ACF utiliza bandas aproximadas de Bartlett; la PACF utiliza la banda aproximada usual. La identificación se realiza por separado sobre las ramas `D = 0` y `D = 1`. Los criterios AIC y BIC se ordenan **dentro de cada rama D** y no se comparan directamente entre órdenes de diferenciación distintos. Los criterios se calculan con la fórmula CSS del curso sobre una muestra común; los candidatos presentados se reestiman por máxima verosimilitud para su diagnóstico. La detección Chen--Liu está temporalmente desactivada (`ejecutar_tso = FALSE`) porque su ajuste conjunto presentó singularidad numérica. La omisión se registra como pendiente y no como ausencia de atípicos; la serie continúa sin correcciones automáticas.

### Selección interactiva de un único SARIMA

La selección se realiza mediante `analisis/revisar_modelos.R`. La primera tanda presenta hasta cuatro modelos: los mejores por BIC y AIC de cada rama (`D = 0` y `D = 1`), dando prioridad de presentación a BIC. Si AIC y BIC coinciden, se muestra el siguiente candidato distinto por BIC.

El analista puede:

- Introducir el número de **un único modelo** para aprobarlo y registrar la justificación.
- Introducir `n` para rechazar la tanda y revisar los siguientes candidatos por BIC de cada rama.
- Introducir `q` para pausar; los ajustes y diagnósticos de la tanda quedan en caché.

El procedimiento continúa por tandas hasta que se seleccione un solo SARIMA o se agoten todos los candidatos. Rechazar cada tanda con `n` hasta el final es una salida válida: no se fuerza la aprobación de un modelo si los diagnósticos residuales no la respaldan. En ese caso, el script registra el estado `todos_rechazados` cuando cada candidato fue revisado y rechazado; si hubo fallos de estimación u otros estados, registra `candidatos_agotados` y conserva la distinción en la bitácora.

El estado final se guarda en `salidas/revision_seleccion_sarima/estado_revision.rds` y `estado_revision.csv`. El historial y los diagnósticos individuales por tanda permanecen en la misma carpeta. Si se vuelve a ejecutar `analisis/revisar_modelos.R` con los 27 candidatos ya resueltos, el programa recupera la bitácora y las cachés compatibles, no vuelve a pedir los rechazos ni estima de nuevo los modelos; únicamente formaliza el estado final. El informe QMD conserva ese cierre sin SARIMA aprobado y no fuerza una validación del SARIMA rechazado. La etapa 6 vigente es independiente: compara los dos SARIMAX finalistas con ETS e ingenuo estacional. La incorporación del calendario no se asume como solución automática de la autocorrelación; debe comprobarse con los diagnósticos y la validación predictiva.

## Etapas 4–5: modelación SARIMAX

Las etapas 4 y 5 están implementadas en `analisis/funciones_sarimax.R` y se ejecutan por separado de las etapas 0–3. El flujo lee `salidas/fase_etapas_0_3.rds`, conserva la serie transformada y el calendario ya construidos y no vuelve a calcular Box–Cox ni a estimar los SARIMA de referencia. La configuración se encuentra en `config/decisiones_sarimax.R`.

### Etapa 4: preparación de regresores e identificación

- Se comprueba que la matriz de calendario tenga las 15 columnas previstas, esté alineada con la serie y no contenga valores no finitos.
- Para cada rama se aplica a la matriz exógena la misma diferenciación que recibe la respuesta, y se comprueban rango, columnas nulas, dependencias lineales, condición numérica y correlación máxima absoluta.
- En `D = 0` se conservan los 15 regresores de calendario. En `D = 1`, los seis indicadores de día de semana se anulan por la diferencia de rezago siete; se conservan los nueve indicadores de festivos y eventos. La decisión de constante o deriva de la etapa 3 se respeta sin volver a seleccionarla.
- La EACF se calcula sobre los residuos de una regresión preliminar con los regresores diferenciados. La regla triangular 4 × 6, el criterio de respaldo y las restricciones estacionales ACF/PACF se heredan de la identificación existente, pero se aplican a la señal residual de la parte exógena.

### Etapa 5: estimación y diagnóstico

- Cada candidato se estima por CSS para comparar AIC y BIC en una muestra común dentro de cada rama `D`.
- Los candidatos con ajuste CSS válido se reestiman por máxima verosimilitud (ML). Se registran AIC/BIC de ML, coeficientes, errores estándar, significancia aproximada, raíces AR/MA, ACF/PACF residual, Ljung–Box en los rezagos semanales 7, 14 y 21, y Jarque–Bera.
- Los resultados se mantienen separados por `D`; no se crea un ranking global entre `D = 0` y `D = 1`. La significancia individual de cada regresor se reporta, pero no se exige que todos los indicadores exógenos sean significativos por separado.
- No se aprueba ningún modelo automáticamente. La revisión interactiva permite seleccionar uno que tenga raíces admisibles y que no rechace ruido blanco según Ljung–Box; también permite rechazar tandas con `n` o pausar con `q`. La normalidad y la significancia de coeficientes se muestran como elementos adicionales de juicio, no como sustitutos del diagnóstico de autocorrelación.

### Ejecución de las etapas 4–5

Desde la raíz del proyecto en RStudio: 

```r
source("analisis/ejecutar_sarimax.R")
```

Desde terminal: 

```bash
Rscript analisis/ejecutar_sarimax.R
```

La firma de caché incluye la salida base 0–3, los scripts `R/`, las funciones y el archivo de configuración SARIMAX. Para volver a estimar únicamente SARIMAX, sin reconstruir las etapas 0–3:

```r
options(st5.sarimax.force = TRUE)
source("analisis/ejecutar_sarimax.R")
options(st5.sarimax.force = FALSE)
```

O desde terminal: `Rscript analisis/ejecutar_sarimax.R --forzar`.

Una vez generada la caché, revisar candidatos y registrar la decisión: 

```r
source("analisis/revisar_sarimax.R")
```

Para reiniciar solo la decisión interactiva (sin repetir estimaciones): `Rscript analisis/revisar_sarimax.R --reiniciar-decision`.

Los principales resultados quedan en `salidas/`: `etapa4_resumen_xreg_sarimax.csv`, `etapa4_detalle_xreg_sarimax.csv`, las matrices diferenciadas por rama, EACF, ventanas y candidatos, y las tablas de comparación CSS/ML, parámetros, raíces, ACF/PACF, Ljung–Box y Jarque–Bera. La caché completa es `salidas/etapas_4_5_sarimax.rds`. La selección interactiva, si se realiza, se guarda en `salidas/seleccion_sarimax.rds` y su bitácora en `salidas/revision_sarimax/`.

El QMD principal incorpora apartados de las etapas 4–5 y de la validación predictiva de cuatro candidatos. Lee las tablas y resultados guardados; no ejecuta ni reestima los backtests durante el render. La evaluación se ejecuta por separado con `source("analisis/ejecutar_validacion.R")`.

### Refinamiento y diagnóstico de los dos finalistas d=1,D=0

El refinamiento actual conserva como co-finalistas `SARIMAX(1,1,1)(0,0,1)[7]` y `SARIMAX(1,1,1)(1,0,0)[7]`. No se declara un modelo definitivo porque las diferencias AIC/BIC son prácticamente nulas y los diagnósticos no muestran una ventaja consistente. La comparación y la decisión provisional están documentadas en `INFORME_REVISION_FINALISTAS_SARIMAX_D1.md`.

Para exportar nuevamente los diagnósticos sin reestimar los modelos:

```r
source("analisis/exportar_diagnosticos_refinamiento.R")
```

El exportador usa las fechas originales, alinea residuos y valores ajustados mediante sus índices temporales, comprueba que los residuos coincidan con los guardados y se detiene si no puede demostrar la correspondencia. También exporta raíces y tablas comparativas. Antes de usar los gráficos nuevos, comprobar `salidas/diagnosticos_residuales_d1/verificacion_alineacion_temporal.csv`. La última exportación de diagnósticos está guardada en `salidas/diagnosticos_residuales_d1/`; su verificación de alineación temporal forma parte del registro de la etapa 5.


### Identificación Chen–Liu de atípicos en los dos co-finalistas

La detección Chen–Liu ya se ejecutó correctamente para los dos candidatos `d=1,D=0`, con orden fijo y los once regresores de calendario. La ejecución localizó 35 candidatos y retuvo 23 efectos finales para `SARIMAX(1,1,1)(0,0,1)[7]`; localizó 37 y retuvo 20 para `SARIMAX(1,1,1)(1,0,0)[7]`. Todos los efectos finales cumplen `|t| >= 3.5` en la estimación conjunta. La comparación por fecha-tipo deja 19 efectos comunes y cinco pares dependientes del modelo; ambos grupos están documentados en `REVISION_IDENTIFICACION_ATIPICOS_CLASE_25_26.md` y `salidas/identificacion_atipicos_sarimax_d1/revision_manual_eventos_finales.csv`.

Los resultados se conservan en `salidas/identificacion_atipicos_sarimax_d1/`. La serie original y las cachés de modelos no se modifican. Las series ajustadas son provisionales y específicas de cada candidato. No se reestima Box–Cox ni se ejecuta `auto.arima`.

Para repetir la detección solo si se requiere una nueva ejecución controlada:

```r
source("analisis/identificar_atipicos_sarimax.R")
```

Para normalizar las llamadas `arima` dentro de los RDS existentes, sin reestimar Chen–Liu, ejecutar una sola vez:

```r
source("analisis/normalizar_llamadas_atipicos.R")
```

## Etapa 6: validación predictiva de cuatro candidatos

La comparación se realiza entre los dos SARIMAX finalistas (`SARIMAX(1,1,1)(0,0,1)[7]` y `SARIMAX(1,1,1)(1,0,0)[7]`), un ETS automático y el ingenuo estacional semanal. Los órdenes de los SARIMAX y sus once regresores de calendario se mantienen fijados; la validación evalúa estas especificaciones condicionada a las decisiones previas, no repite la búsqueda de órdenes ni la selección de exógenas.

El protocolo usa 75 orígenes, divididos en tres bloques de 25, con horizonte de 14 días y entrenamiento mínimo de 730 observaciones. Se comparan una ventana expansiva y otra deslizante de 730 días. En cada origen, Chen–Liu se ejecuta exclusivamente con la muestra de entrenamiento y con los órdenes SARIMAX fijos. La intervención LS del 21-mar-2020 solo se incorpora cuando esa fecha ya forma parte del entrenamiento; no se introduce información del futuro en orígenes anteriores.

Los cuatro métodos se evalúan contra los conteos diarios originales de las mismas fechas objetivo. Se reportan MAE, RMSE, MASE y sMAPE; cobertura y amplitud de intervalos del 80 % y 95 %; comparación Diebold–Mariano con pérdida cuadrática, corrección HLN/HAC y ajuste Holm; sensibilidad por bloques y entre ventanas. Los referentes ETS e ingenuo estacional son modelos univariados sin regresores exógenos y se interpretan como benchmarks de referencia.

Los tres lanzadores ejecutan el mismo protocolo con distinto paralelismo:

```r
source("analisis/ejecutar_validacion.R")             # 2 workers
source("analisis/ejecutar_validacion_3_workers.R")   # 3 workers
source("analisis/ejecutar_validacion_4_workers.R")   # 4 workers
```

O desde terminal:

```bash
Rscript analisis/ejecutar_validacion.R
Rscript analisis/ejecutar_validacion_3_workers.R
Rscript analisis/ejecutar_validacion_4_workers.R
```

Los tres conservan los mismos orígenes, modelos, métricas y checkpoints; solo cambia el número de workers. Por tanto, se puede cambiar de lanzador para continuar el cálculo sin invalidar los checkpoints completos. La cantidad de workers utilizada queda anotada en `resumen_ejecucion.csv`.

Para forzar el recálculo de los checkpoints de la firma vigente:

```bash
Rscript analisis/ejecutar_validacion.R --forzar
# También se puede usar --forzar con los lanzadores de 3 o 4 workers.
```

La configuración se mantiene en `config/decisiones_validacion_sarimax.R`. Los pronósticos, métricas, diagnósticos de fallos, eventos Chen–Liu detectados dentro de cada entrenamiento y resultados reproducibles se guardan en `salidas/validacion_cuatro_candidatos_sarimax/`; los checkpoints se conservan en `salidas/validacion_checkpoint_cuatro_candidatos/`. El detalle metodológico está en `ETAPA_6_VALIDACION_PREDICTIVA_SARIMAX.md`.

## Ejecución

Desde la raíz del repositorio, en RStudio:

```r
source("analisis/ejecutar_analisis.R")
source("analisis/revisar_modelos.R")
source("analisis/ejecutar_sarimax.R")
source("analisis/revisar_sarimax.R")
```

También se puede ejecutar desde una terminal con R:

```bash
Rscript analisis/ejecutar_analisis.R
Rscript analisis/revisar_modelos.R
Rscript analisis/ejecutar_sarimax.R
Rscript analisis/revisar_sarimax.R
```

Para recalcular las etapas 0–3 ignorando la caché desde RStudio:

```r
options(st5.force = TRUE)
source("analisis/ejecutar_analisis.R")
options(st5.force = FALSE)
```

Desde una terminal también se puede utilizar:

```bash
Rscript analisis/ejecutar_analisis.R --forzar
```

Para reiniciar únicamente el historial y la decisión interactiva (sin borrar la caché de las etapas 0–3):

```bash
Rscript analisis/revisar_modelos.R --reiniciar-decision
```

La caché de etapas 0–3 se guarda en `salidas/etapa_seleccion_modelo.rds`. Su firma incorpora los datos, los scripts, las decisiones, las versiones de R y de los paquetes y la versión del protocolo. Los cambios metodológicos invalidan automáticamente una caché incompatible.

## Informe

El documento principal que se conserva y actualizará es `informe/analisis_incidentes_motocicleta.qmd`. Para generar su versión HTML:

```bash
quarto render informe/analisis_incidentes_motocicleta.qmd --to html
```

Las dos versiones QMD antiguas se retiraron del proyecto. El PDF de una entrega anterior se conserva en `informe/historico/` como respaldo, no como informe definitivo.

## Archivos principales

- `R/00_lectura.R`: reconstrucción de la serie diaria.
- `R/01_transformacion.R`: Box–Cox, procedimiento conservado.
- `R/02_calendario_colombia.R`: calendario colombiano y matriz exógena para SARIMAX.
- `R/02_intervencion.R`: funciones de intervención conservadas para su uso posterior, una vez documentadas las fuentes y definidas las covariables.
- `R/03_integracion.R`: HEGY, ADF, KPSS y ACF/PACF.
- `R/04_identificacion.R`: EACF, regla 4 × 6 y rejilla estacional.
- `R/05_modelos.R`: estimación CSS/ML y criterios AIC/BIC.
- `R/06_diagnostico.R`: raíces, parámetros, diagnósticos residuales y funciones Chen–Liu con control QR del diseño diferenciado.
- `R/07_flujo_analisis.R`: flujo de las etapas 0–3 y finalización heredada para etapas posteriores.
- `R/08_cache_resultados.R`: caché y recuperación de las etapas 0–3.
- `analisis/ejecutar_analisis.R`: exportación de tablas y figuras.
- `analisis/revisar_modelos.R`: menú interactivo de selección de un único SARIMA.
- `analisis/funciones_sarimax.R`: preparación de regresores, identificación, estimación y diagnósticos SARIMAX (etapas 4–5).
- `ETAPAS_4_5_SARIMAX.md`: detalle metodológico y guía de ejecución de las etapas 4 y 5.
- `analisis/ejecutar_sarimax.R`: ejecución y caché independiente de SARIMAX.
- `analisis/revisar_sarimax.R`: menú interactivo para revisar y seleccionar una especificación SARIMAX.
- `config/decisiones_sarimax.R`: configuración independiente de SARIMAX.
- `analisis/funciones_validacion.R`: funciones del flujo histórico SARIMA, conservadas como referencia y no utilizadas por la validación vigente de cuatro candidatos.
- `analisis/funciones_validacion_cuatro_candidatos.R`: funciones del backtest rolling-origin de los dos SARIMAX, ETS e ingenuo estacional.
- `analisis/ejecutar_validacion_cuatro_candidatos.R`: motor de la validación de cuatro candidatos.
- `config/decisiones_validacion_sarimax.R`: definición versionada de orígenes, ventanas, candidatos, exógenas y métricas.
- `ETAPA_6_VALIDACION_PREDICTIVA_SARIMAX.md`: protocolo y guía de interpretación de la etapa 6.
- `docs/AUDITORIA_CUMPLIMIENTO_HITOS_H1_H5.md`: revisión del estado del proyecto frente a los requisitos H1–H5 del enunciado y la guía.
- `analisis/ejecutar_validacion.R`: punto de entrada oficial de la etapa 6.
- `config/decisiones_validacion_sarimax.R`: fechas, ventanas, horizonte y configuración del protocolo.
- `analisis/identificar_atipicos_sarimax.R`: identificación Chen–Liu controlada en los dos co-finalistas.
- `ETAPA_IDENTIFICACION_ATIPICOS_SARIMAX.md`: decisiones, resultados y continuidad de la identificación Chen–Liu.
- `REVISION_IDENTIFICACION_ATIPICOS_CLASE_25_26.md`: auditoría de los eventos, grupos cercanos y coincidencias con el calendario, siguiendo la clase 25–26.
- `analisis/normalizar_llamadas_atipicos.R`: normaliza las llamadas guardadas en los RDS sin reestimar los modelos.
- `config/decisiones_analisis.R`: decisiones metodológicas de esta reconstrucción.
- `informe/analisis_incidentes_motocicleta.qmd`: informe principal.
- `informe/Referencias.bib`: bibliografía.
