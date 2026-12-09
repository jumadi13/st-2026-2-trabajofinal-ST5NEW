# Identificación de atípicos en los dos co-finalistas SARIMAX

## Estado vigente

**Chen–Liu ejecutado correctamente en ambos modelos el 08-12-2026.** La revisión de resultados, grupos de fechas y coincidencias con el calendario está documentada en `REVISION_IDENTIFICACION_ATIPICOS_CLASE_25_26.md`.

## Decisiones conservadas

- Serie diaria: 2015-01-01 a 2021-08-31, 2435 observaciones.
- Transformación Box–Cox: `lambda = 0.68`; no se reestima.
- Frecuencia semanal: `s = 7`.
- Co-finalistas: `SARIMAX(1,1,1)(0,0,1)[7]` y `SARIMAX(1,1,1)(1,0,0)[7]`.
- Diferenciación: `d = 1`, `D = 0`; no se incorpora deriva.
- Regresores fijos: los once conservados en el refinamiento SARIMAX.
- No se ejecuta `auto.arima` ni una búsqueda nueva de órdenes.
- No se altera la serie original ni las cachés de etapas anteriores.

## Procedimiento utilizado

Se siguió el procedimiento Chen–Liu descrito en la clase 25–26: localizar AO, IO, LS y TC; ajustar/reestimar con el orden ARIMA fijo; y obtener los efectos finales mediante estimación conjunta. Para TC se fijó `delta = 0.7`. Se usó `cval = 3.5`, `maxit = 1`, `maxit.iloop = 4` y `maxit.oloop = 4`.

Antes de la etapa de estimación se verificó la matriz conjunta de los once regresores fijos y los efectos candidatos después de aplicar las diferencias del modelo. Ambos diseños conservaron rango completo 11/11; condición escalada tras `d=1`: 4.8593. Ningún candidato fue descartado por dependencia lineal del control QR.

## Resultados locales

| Indicador | MA estacional | AR estacional |
|---|---:|---:|
| Candidatos localizados | 35 | 37 |
| Retenidos por QR | 35 | 37 |
| Descartados por QR | 0 | 0 |
| Efectos finales | 23 | 20 |
| Mínimo `|t|` | 3.5202 | 3.5052 |
| Tiempo de ejecución | 57.53 s | 41.98 s |
| `tsoutliers` | 0.6.10 | 0.6.10 |

Los efectos finales se estimaron en conjunto con los once regresores de calendario. Los 23 y 20 efectos superan el umbral `|t| >= 3.5`. Las series ajustadas provisionales contienen las 2435 fechas, y cumplen numéricamente `serie_ajustada = serie_original_BoxCox - efecto_atipicos`.

## Decisión de revisión

- **Núcleo común provisional:** 19 parejas fecha–tipo aparecen en ambos modelos y se conservan como conjunto de tratamiento principal.
- **Sensibilidad dependiente del modelo:** 2020-07-24 (TC en MA e IO en AR), 2020-07-27 IO (solo MA), 2021-01-12 LS (solo MA) y 2021-01-16 TC (solo MA). Se conservan por separado; no se fuerzan dentro de la lista común.
- **Candidatos iniciales no retenidos:** no se incorporan a la tabla final. Su detalle está en `revision_manual_candidatos_no_retenidos.csv`.
- **21-03-2020:** LS común muy significativo, asociado temporalmente al inicio de la Cuarentena por la Vida en Medellín y Antioquia. Se conserva como intervención LS conocida en los modelos SARIMAX; no se duplica como una segunda intervención desconocida en la misma fecha.
- **Calendario:** revisar coincidencias documentadas en `revision_manual_eventos_finales.csv`. Los indicadores incluidos en el modelo ya controlan patrones medios; un efecto residual de fecha concreta no se elimina automáticamente. Los indicadores de puente viernes y días previos a Semana Santa fueron excluidos durante el refinamiento y se anotan como cautelas.

## Salidas vigentes

Directorio: `salidas/identificacion_atipicos_sarimax_d1/`.

- `resumen_ejecucion.csv`
- `preflight_matriz_exogena.csv`
- `comparacion_atipicos_finalistas.csv`
- `revision_manual_eventos_finales.csv`
- `revision_manual_candidatos_no_retenidos.csv`
- `revision_manual_resumen_modelos.csv`
- `SARIMAX_*_atipicos.csv`
- `SARIMAX_*_serie_ajustada_provisional.csv`
- `SARIMAX_*_resultado.rds`
- `identificacion_atipicos_finalistas.rds`
- `SARIMAX_*_registro.txt` (registro resumido)

Los registros extensos se conservaron en `historico_registros_extensos_20261208_153211/`. La auditoría CSV obsoleta se movió a `historico_archivos_obsoletos/`; el ZIP interno desactualizado se retiró.

## Limpieza de llamadas guardadas en RDS

`R/06_diagnostico.R` evita imprimir el objeto `arima` completo en futuras ejecuciones: escribe una tabla compacta de coeficientes/errores estándar y normaliza la cabeza de la llamada del ajuste conjunto a `arima` antes de almacenarlo. Para normalizar también las llamadas guardadas en los objetos RDS ya generados, ejecutar una sola vez desde la raíz:

```r
source("analisis/normalizar_llamadas_atipicos.R")
```

El script crea primero una copia de seguridad, cambia únicamente la cabeza de las llamadas `fit0$call` y `fit$call` a `arima` y vuelve a guardar los RDS. No reestima los modelos ni ejecuta Chen–Liu.

## Continuidad

La fase de identificación queda cerrada con 19 efectos comunes como núcleo provisional y cinco pares fecha–tipo dependientes del modelo en análisis de sensibilidad. Ambos SARIMAX siguen siendo candidatos; no se selecciona uno todavía. La siguiente fase es la comparación predictiva conjunta con el ingenuo estacional y el modelo de suavizamiento exponencial. La evaluación debe conservar la serie original como referencia observada y documentar por separado el uso de series ajustadas para el entrenamiento.
