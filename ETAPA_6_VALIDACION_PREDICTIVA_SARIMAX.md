# Etapa 6. Validación predictiva de cuatro candidatos

## Objetivo

Comparar en fechas objetivo comunes los dos SARIMAX finalistas con dos referencias univariadas: ETS automático e ingenuo estacional semanal. No se elige el modelo por AIC/BIC de entrenamiento; se evalúa el error de pronóstico fuera de muestra mediante orígenes temporales móviles.

## Modelos

| Candidato | Especificación | Información utilizada |
|---|---|---|
| SARIMAX-MA | (1,1,1)(0,0,1)[7] | 11 regresores de calendario y LS conocido cuando ya observado |
| SARIMAX-AR | (1,1,1)(1,0,0)[7] | 11 regresores de calendario y LS conocido cuando ya observado |
| ETS | `forecast::ets(model = "ZZZ")` | Univariado; Box–Cox con lambda fijo 0.68 |
| Ingenuo estacional | `forecast::snaive(period = 7)` | Univariado; conteos originales |

Los modelos SARIMAX mantienen `d=1`, `D=0`, periodo 7, sin deriva y las once exógenas finales. Las especificaciones se mantienen fijas durante esta evaluación; no se vuelve a seleccionar el orden ni los regresores. Esto debe interpretarse como validación condicional a la selección previa.

## Orígenes y ventanas

Se usan tres bloques de 25 orígenes, con horizonte 14:

| Bloque | Fechas de origen | Fechas objetivo |
|---|---|---|
| Prepandemia 2019 | 01/11/2019–25/11/2019 | 02/11/2019–09/12/2019 |
| Transición de restricciones 2020 | 09/03/2020–02/04/2020 | 10/03/2020–16/04/2020 |
| Régimen reciente 2021 | 24/07/2021–17/08/2021 | 25/07/2021–31/08/2021 |

Cada uno de los 75 orígenes se ejecuta bajo:

- ventana expansiva desde el inicio de la serie hasta el origen;
- ventana deslizante con 730 observaciones hasta el origen.

El entrenamiento mínimo es de 730 observaciones. Cada objetivo puede aparecer en más de un origen y horizonte; las métricas resumen instancias de pronóstico rolling-origin, no un conjunto de fechas objetivo únicas.

## Tratamiento dentro de cada origen

1. Se toma únicamente la muestra de entrenamiento disponible en el origen.
2. Se transforma la respuesta Box–Cox con `lambda = 0.68`.
3. Para cada SARIMAX se incorpora la matriz de calendario de 11 columnas. La intervención LS de 21/03/2020 se incluye solamente si esa fecha ya está en el entrenamiento; antes de ella no se anticipa el evento.
4. Chen–Liu se ejecuta sobre el entrenamiento con el orden SARIMAX fijo, tipos AO/IO/LS/TC, umbral 3.5 y `delta_TC = 0.7`. Los efectos detectados se estiman exclusivamente con el entrenamiento y se retiran de esa respuesta antes de reestimar el SARIMAX. No se inspeccionan los datos de prueba.
5. Se reestima el SARIMAX fijo por ML. Para pronosticar la serie observada se proyectan al horizonte futuro los efectos de los atípicos retenidos: AO no tiene efecto posterior; IO se propaga con la función de respuesta del ARIMA ajustado; LS permanece; TC decae con `delta = 0.7`. Esos efectos se reincorporan a la media y a los límites predictivos en escala Box–Cox antes de invertir la transformación. La proyección utiliza únicamente fechas, tipos, efectos y parámetros estimados en el entrenamiento. Se generan 14 pronósticos y sus intervalos.
6. ETS se ajusta automáticamente sobre la respuesta Box–Cox y se invierte la transformación con ajuste de sesgo. El ingenuo estacional se ajusta sobre los conteos originales.
7. Los cuatro pronósticos se comparan contra los conteos observados originales. La serie de prueba no se modifica ni se ajusta por atípicos detectados con información posterior.

Si Chen–Liu, la proyección de efectos futuros o el ajuste SARIMAX falla en un origen, ese candidato se registra como fallido y no se sustituye silenciosamente por un ajuste diferente. Las métricas se calculan sobre los mismos pares origen–fecha–horizonte en que los cuatro candidatos tienen pronóstico válido.

## Métricas

- MAE, RMSE, MASE (escalador estacional calculado en el entrenamiento de cada origen) y sMAPE.
- Cobertura empírica y ancho medio de los intervalos del 80 % y 95 %.
- Resultados por horizonte, bloque y globales.
- Los intervalos son condicionales a los parámetros estimados en cada origen; la variabilidad reportada corresponde a la distribución predictiva del modelo ajustado y no incorpora por separado incertidumbre adicional por selección del orden, detección del tipo de atípico o estimación de cada efecto de intervención.
- Diebold–Mariano con pérdida cuadrática, estimación HAC/Newey–West truncada según el horizonte y corrección Harvey–Leybourne–Newbold (HLN). Los contrastes se calculan separadamente por bloque, horizonte y ventana (expansiva/deslizante); se ajustan valores p mediante Holm dentro de cada ventana/bloque. Si existen orígenes fallidos, la estimación HAC conserva las distancias reales entre identificadores de origen y no comprime los huecos. Dado que cada combinación bloque–horizonte dispone como máximo de 25 orígenes y los pronósticos son solapados, los contrastes DM son evidencia complementaria y no deben decidir por sí solos el modelo ganador; se interpretan junto con los errores descriptivos y la cobertura de intervalos.
- Sensibilidad al excluir el bloque de transición de 2020, calculada para ventana expansiva y deslizante; el bloque excluido está definido por los 25 orígenes de 09/03/2020 a 02/04/2020, no por todas las observaciones con fecha objetivo en 2020.
- Sensibilidad entre ventana expansiva y ventana deslizante.

## Ejecución

Desde la raíz del proyecto:

```r
source("analisis/ejecutar_validacion.R")
```

Desde terminal:

```bash
Rscript analisis/ejecutar_validacion.R
```

Recalcular desde cero el checkpoint de la firma actual:

```bash
Rscript analisis/ejecutar_validacion.R --forzar
```

La configuración está en `config/decisiones_validacion_sarimax.R`. El detalle del cálculo y de la reanudación está en `OPTIMIZACION_VALIDACION.md`.

## Archivos de salida

`salidas/validacion_cuatro_candidatos_sarimax/`:

- `origenes_validacion.csv`, `protocolo_validacion.csv`;
- `pronosticos_expansiva.csv`, `pronosticos_deslizante.csv`;
- `metricas_horizonte_expansiva.csv`, `metricas_por_bloque_expansiva.csv`, `metricas_globales_expansiva.csv`;
- `cobertura_horizonte_expansiva.csv`, `cobertura_por_bloque_expansiva.csv`;
- métricas y cobertura por horizonte, por bloque y globales para ventana deslizante;
- `diebold_mariano_hln_expansiva.csv`, `diebold_mariano_hln_deslizante.csv`;
- `diebold_mariano_hln_sin_bloque_2020.csv` (legado/expansiva), `diebold_mariano_hln_sin_bloque_2020_expansiva.csv`, `diebold_mariano_hln_sin_bloque_2020_deslizante.csv` y `diebold_mariano_hln_sin_bloque_2020_ambas_ventanas.csv`;
- `metricas_sin_bloque_2020.csv` (legado/expansiva), `metricas_sin_bloque_2020_ambas_ventanas.csv`, `metricas_sin_bloque_2020_por_bloque_ambas_ventanas.csv`, `metricas_globales_sin_bloque_2020.csv`, `sensibilidad_ventanas.csv`;
- `resumen_fallos_modelos_tso.csv`, `muestras_comunes.csv` (separan claves origen–fecha–horizonte comunes de registros de pronóstico de los cuatro modelos);
- archivos de atípicos detectados en los entrenamientos por origen, contribuciones futuras de esos efectos en escala Box–Cox y `resultado_validacion.rds`.

Las figuras se guardan en `figs/validacion_cuatro_candidatos_sarimax/`. Los checkpoints se guardan por firma en `salidas/validacion_checkpoint_cuatro_candidatos/`.

## Resultado de la ejecución local

La ejecución local registrada en `resumen_ejecucion.csv` terminó **sin fallos**, con 75 orígenes por ventana, horizonte de 14 días, 1.050 pronósticos por modelo y ventana, cuatro candidatos, tres workers y muestras comunes completas (4.200 registros comparables por ventana). No se registraron orígenes fallidos ni fallos Chen--Liu.

En la evaluación completa, SARIMAX obtuvo los menores errores puntuales globales: MAE de aproximadamente 16.52 y RMSE de 22.65 en la ventana expansiva, frente a 17.26 y 23.32 de ETS; en ventana deslizante, SARIMAX alcanzó MAE de 16.60--16.61 y RMSE de 22.81--22.87, frente a 17.42 y 23.80 de ETS. Sin embargo, al excluir el bloque de transición de 2020, ETS pasó a tener menor error global en ambas ventanas (MAE 13.16 y RMSE 15.75 en expansiva; MAE 13.21 y RMSE 15.97 en deslizante). La conclusión descriptiva depende, por tanto, del subperiodo.

En la evaluación completa se realizaron 252 comparaciones DM-HLN por ventana; ninguna resultó significativa después del ajuste de Holm. Al excluir el bloque de 2020 quedan 168 comparaciones por ventana y tampoco hay resultados significativos después de Holm. Los SARIMAX presentan subcobertura importante: aproximadamente 59.6 % para el intervalo nominal del 80 % y 75.4 % para el nominal del 95 % en la evaluación expansiva completa. ETS también subcubre, pero en menor medida.

**Estado H5:** la validación numérica está ejecutada y cubre las cuatro piezas exigidas (origen móvil, cobertura, DM y sensibilidad en dos dimensiones: ventana y subperiodo). No obstante, no debe presentarse como metodológicamente cerrada hasta resolver el uso de `lambda = 0.68` fijo en todos los orígenes. La guía exige que Box--Cox se estime con el entrenamiento de cada origen, salvo que el grupo justifique que el valor fue fijado externamente y antes del protocolo. La elección de órdenes y regresores también se hizo antes del backtest con el análisis global; por eso el alcance reportado es una validación condicional a esas decisiones, no una validación anidada de todo el procedimiento.

El entorno de esta revisión no tiene R/Rscript y no permite reejecutar el motor ni renderizar el Quarto. Los resultados numéricos anteriores se leen de los artefactos generados por la ejecución local; los cambios en este paquete se verificaron estáticamente.
