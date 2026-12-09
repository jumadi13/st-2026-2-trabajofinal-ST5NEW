# Implementación de las etapas 0–3

## Alcance

Esta reconstrucción conserva la arquitectura del repositorio, el flujo interactivo de aprobación de modelos y la caché. No reutiliza la selección SARIMA, las matrices de modelos ni los resultados de validación de la ejecución anterior.

## Cambios aplicados

### Etapa 0. Reinicio metodológico

- Se conserva la estructura de carpetas, los scripts principales, el menú interactivo y el sistema de caché.
- `config/decisiones_analisis.R` deja `modelo_final`, `D_final` e intervención en `NULL`; `d_final` permanece en cero.
- Los resultados antiguos, incluidas las figuras históricas, se archivan en `salidas/historico_pre_reconstruccion/`; las carpetas activas de salidas y figuras comienzan limpias.
- Se conserva como único documento fuente `informe/analisis_incidentes_motocicleta.qmd`; las dos versiones QMD antiguas se retiraron. Los HTML y el PDF anteriores se guardan en `informe/historico/`.
- La firma y versión de la caché cambian para impedir que una caché metodológicamente incompatible se recupere.

### Etapa 1. Serie diaria

- Se conserva `R/00_lectura.R` y la regla de depuración por combinación de `NRO_RADICADO` y `FECHA_INCIDENTE`.
- La lectura vuelve a construir la serie diaria y completa los días sin incidentes.
- No se altera el XLSX original.
- La URL oficial de los datos y las definiciones conceptuales de incidente/radicado quedan pendientes para una etapa documental posterior.

### Etapa 2. Calendario colombiano

- Se agrega `R/02_calendario_colombia.R`.
- Se implementan los festivos nacionales previstos en la Ley 51 de 1983, incluidos los festivos trasladables y los calculados desde Pascua.
- Se crean indicadores de día de semana, categorías de festivo, Jueves/Viernes Santo, días previos a Semana Santa, viernes previo a festivo observado en lunes, martes de retorno, víspera de Navidad y víspera de Año Nuevo.
- Se exporta una matriz de regresores futura para SARIMAX. No se incorpora todavía a los ajustes SARIMA de esta fase.
- La prueba F de días de semana es exploratoria; debe confirmarse en la estimación SARIMAX con errores ARIMA.

### Etapa 3. Transformación, integración e identificación

- Se conserva el procedimiento de Box–Cox de `R/01_transformacion.R` y el parámetro fijado `lambda = 0.68`.
- Se mantiene `d = 0`.
- Se construyen dos ramas de identificación: `D = 0` y `D = 1`, sin adoptar automáticamente una de ellas.
- En `D = 0`, la EACF se calcula sobre residuos de seis indicadores de día de semana para separar el patrón semanal determinístico de la dependencia ARMA.
- En `D = 1`, la EACF se calcula sobre la serie con una diferencia estacional de periodo siete.
- La EACF determina los pares regulares `(p,q)` mediante el vértice superior izquierdo del triángulo de valores no significativos. En ventanas `4 × 6` se cuentan únicamente las `X` dentro de ese triángulo escalonado (máximo una `X`); no se cuentan las celdas inferiores a la izquierda del vértice. Si una rama no tiene ningún vértice estricto, el respaldo selecciona hasta dos vértices con el menor número triangular de `X`, con desempate por menor `p+q`, luego `p` y `q`; se etiquetan como respaldo y no como admisibles estrictos.
- Se mantiene el procedimiento del proyecto para restringir `(P,Q)` mediante ACF/PACF en los rezagos estacionales `s`, `2s`, `3s` y `4s`, usando bandas aproximadas de Bartlett para la ACF.
- AIC y BIC se calculan y ordenan separadamente dentro de cada rama `D`; no se comparan directamente entre `D = 0` y `D = 1`.
- Los criterios CSS se calculan sobre una muestra común. Los finalistas de cada rama se reestiman por ML para revisión.
- El 21-mar-2020 se documenta como intervención de cambio de nivel (LS) asociada al inicio de la Cuarentena por la Vida en Medellín y Antioquia. Su efecto se estima en los modelos SARIMAX de las etapas 4–5; no se cuantifica en las etapas 0–3.

## Selección interactiva de un único SARIMA

Ejecutar `analisis/revisar_modelos.R` después de completar `analisis/ejecutar_analisis.R`.

- Primera tanda: mejor candidato por BIC de `D = 0`, mejor candidato por BIC de `D = 1`, mejor candidato por AIC distinto de `D = 0` y mejor candidato por AIC distinto de `D = 1`.
- Si AIC y BIC coinciden dentro de una rama, se presenta el siguiente candidato distinto por BIC.
- El analista puede aprobar exactamente un modelo, introducir `n` para rechazar la tanda y revisar los siguientes candidatos por BIC de cada rama, o introducir `q` para pausar.
- La selección aprobada requiere una justificación escrita y se guarda con historial y diagnósticos.
- Los candidatos con errores de estimación o raíces que incumplen causalidad/invertibilidad no se pueden aprobar.
- El proceso puede terminar con un SARIMA aprobado o con todos los candidatos agotados y rechazados. Rechazar con `n` hasta el final es una salida válida; no se debe forzar un modelo cuando los residuos no superan Ljung–Box.
- El cierre sin aprobación se identifica en `salidas/revision_seleccion_sarima/estado_revision.csv` como `todos_rechazados` y deja el flujo disponible para continuar con SARIMAX. No ejecuta el TSO final ni una validación predictiva condicionada a un SARIMA que fue rechazado.

## Ejecución en RStudio

Desde la raíz del proyecto:

```r
source("analisis/ejecutar_analisis.R")
source("analisis/revisar_modelos.R")
```

Para forzar el recálculo de etapas 0–3 desde RStudio:

```r
options(st5.force = TRUE)
source("analisis/ejecutar_analisis.R")
options(st5.force = FALSE)
```

También se admite el argumento `--forzar` desde terminal:

```bash
Rscript analisis/ejecutar_analisis.R --forzar
```

Los resultados y tablas se escriben en `salidas/`; las figuras, en `figs/`. La caché de la fase se almacena en `salidas/etapa_seleccion_modelo.rds`. El menú guarda sus tandas y decisiones en `salidas/revision_seleccion_sarima/`.

## Pendientes para las etapas posteriores

- Documentar URL oficial y definiciones de incidente/radicado.
- Justificar documentalmente las intervenciones del periodo 2020.
- Estimar SARIMAX con el calendario y decidir la especificación definitiva de regresores.
- Actualizar la validación para comparar el único SARIMA elegido, SARIMAX, ETS y naive estacional.
- Actualizar el QMD y renderizar HTML/PDF con los resultados nuevos.

## Verificación

Se efectuó revisión estática de los scripts y balance de delimitadores. Esta implementación no se ejecutó con R en el entorno de preparación; por tanto, las estimaciones estadísticas, las tablas AIC/BIC y el menú deben ejecutarse y verificarse en la instalación local de R del proyecto antes de considerar las etapas 0–3 completadas numéricamente.


## Estado de la detección Chen-Liu

El flujo histórico de las etapas 0–3 conserva `ejecutar_tso = FALSE` en `config/decisiones_analisis.R`. Este indicador no debe cambiarse: la detección preliminar de ese flujo utiliza un SARIMA de referencia y no corresponde a los actuales co-finalistas SARIMAX.

Nota de auditoría: la versión actual de `R/06_diagnostico.R` sí contiene `ajustar_tso_rango_completo()`, una implementación Chen-Liu que aplica un filtro QR a la matriz conjunta `[xreg fijo, efectos de atípicos]` antes del descarte en-masse. La documentación anterior que afirmaba que dicho filtro no se conservaba estaba desactualizada respecto al código presente en el ZIP. El filtro debe considerarse una implementación experimental hasta que se ejecute y se revisen sus resultados en el entorno local de R; no se da por validado únicamente por existir en el código.

Para los dos co-finalistas SARIMAX d=1,D=0 se creó un proceso independiente en `analisis/identificar_atipicos_sarimax.R`. Este proceso no reactiva las etapas 0–3, no modifica sus cachés y no aplica Chen-Liu a la búsqueda completa. Los resultados se guardan en un directorio separado y las series ajustadas se consideran provisionales hasta su revisión manual. La caché histórica de las etapas 0–3 no se invalida ni se reconstruye por este procedimiento.


## Respaldo de identificacion EACF (version 20)

La identificacion aplica primero el criterio estricto acordado: ventana 4x6 y como maximo una X en el triangulo escalonado. Si una rama no contiene vertices admisibles, el flujo ya no se detiene: con `usar_respaldo_eacf = TRUE` selecciona hasta dos vertices con el menor conteo triangular de X. Los empates se ordenan por menor `p+q`, luego `p` y `q`. El diagnostico mantiene `admisible = FALSE` para estos vertices y agrega `seleccionado` y `criterio_seleccion`, de modo que el respaldo se reconoce como exploratorio y no como un resultado que aprobo la regla estricta. La decision final del SARIMA sigue siendo interactiva y se basa en comparacion y diagnosticos posteriores.
