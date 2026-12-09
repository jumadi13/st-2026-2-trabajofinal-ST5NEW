# Decisiones de modelación y validación predictiva

## Candidatos vigentes

No se seleccionó un ganador interno entre los dos SARIMAX refinados. Ambos se conservan como candidatos para la comparación conjunta fuera de muestra:

1. `SARIMAX(1,1,1)(0,0,1)[7]`.
2. `SARIMAX(1,1,1)(1,0,0)[7]`.

Los dos usan `d = 1`, `D = 0`, periodo semanal 7 y las mismas once variables exógenas de calendario:

- `dia_lunes`, `dia_martes`, `dia_miercoles`, `dia_jueves`, `dia_viernes`, `dia_sabado`;
- `festivo_fijo`, `festivo_ley_emiliani`, `jueves_santo`, `viernes_santo`;
- `retorno_martes_posterior_festivo`.

Se conserva Box–Cox con `lambda = 0.68`. La diferenciación estacional permanece fijada en `D = 0` y no se incluye deriva en los modelos con `d = 1`.

## Intervención conocida

El 21 de marzo de 2020 se representa como un cambio de nivel (LS) asociado temporalmente al inicio de la Cuarentena por la Vida en Medellín y Antioquia. La variable indicadora vale cero antes de esa fecha y uno desde ella. La interpretación describe la coincidencia temporal y no atribuye causalidad exclusiva al ajuste.

## Tratamiento de atípicos

Chen–Liu se ejecutó en ambos finalistas con orden fijo y con los once regresores de calendario. Los resultados completos se conservan en `salidas/identificacion_atipicos_sarimax_d1/`. Las series ajustadas son específicas de cada modelo; no se fusionan en una sola serie común. La identificación de atípicos dentro de la validación se vuelve a ejecutar usando solo el entrenamiento disponible en cada origen para evitar fuga de información.

## Candidatos de comparación predictiva

La etapa 6 compara cuatro métodos:

1. `SARIMAX(1,1,1)(0,0,1)[7]`.
2. `SARIMAX(1,1,1)(1,0,0)[7]`.
3. ETS automático (`forecast::ets`, selección `ZZZ`) sobre la serie transformada con lambda fijo 0.68.
4. Ingenuo estacional (`forecast::snaive`) con periodo 7 sobre conteos originales.

Los dos referentes univariados funcionan como benchmarks; no incorporan las once variables de calendario ni la intervención LS explícita. Todos los métodos producen pronósticos para las mismas fechas objetivo y se evalúan sobre los conteos diarios originales.

## Protocolo temporal

Se fijan 75 orígenes de pronóstico, en tres bloques de 25, con horizonte de 14 días:

| Bloque | Orígenes | Fechas objetivo |
|---|---|---|
| Prepandemia 2019 | 01/11/2019–25/11/2019 | 02/11/2019–09/12/2019 |
| Transición de restricciones 2020 | 09/03/2020–02/04/2020 | 10/03/2020–16/04/2020 |
| Régimen reciente 2021 | 24/07/2021–17/08/2021 | 25/07/2021–31/08/2021 |

En cada origen, los efectos AO/IO/LS/TC identificados por Chen–Liu se estiman solo con los datos disponibles. El entrenamiento utiliza la serie Box–Cox sin esos efectos, pero el pronóstico de la serie observada vuelve a incorporar al horizonte los efectos futuros que correspondan: AO no persiste, IO sigue la respuesta del ARIMA, LS permanece y TC decae con `delta = 0.7`. La contribución futura se calcula con `tsoutliers::outliers.effects()` y los polinomios AR/MA del ajuste del entrenamiento, antes de invertir Box–Cox. Los datos objetivo originales se mantienen intactos.

Cada origen se evalúa con dos esquemas de entrenamiento:

- **Expansivo:** desde el 01/01/2015 hasta el origen.
- **Deslizante:** las 730 observaciones inmediatamente anteriores y hasta el origen.

Cada entrenamiento tiene al menos 730 observaciones. Los SARIMAX mantienen sus órdenes y regresores seleccionados previamente. En cada origen se aplica Chen–Liu solo al tramo de entrenamiento, con orden fijo; no se inspeccionan los datos objetivo para decidir atípicos. La intervención LS solo se incluye cuando la fecha de intervención ya quedó dentro del entrenamiento. Por tanto, los orígenes anteriores al 21/03/2020 no conocen esa intervención futura.

La especificación de órdenes y regresores se fijó con las etapas anteriores usando la serie completa. En consecuencia, este backtest es una evaluación condicional a esas decisiones y no una validación anidada de todo el procedimiento de selección. Esta limitación se conserva al interpretar las métricas.

## Métricas y contrastes

Se calculan:

- MAE, RMSE, MASE y sMAPE en conteos originales;
- cobertura empírica y amplitud media de intervalos del 80 % y 95 %;
- Diebold–Mariano con pérdida cuadrática y estimación HAC/Newey–West truncada al horizonte, corrección HLN y ajuste Holm;
- métricas por horizonte y bloque, sensibilidad al excluir el bloque de 2020 y comparación expansiva frente a deslizante.

Los contrastes DM se calculan dentro de cada bloque y horizonte; no se concatenan segmentos temporales no contiguos. Se exige una muestra común de origen–fecha–horizonte para los cuatro candidatos. Si falla la detección Chen–Liu, la proyección de efectos futuros o el ajuste de algún SARIMAX en un origen, ese pronóstico se registra como fallido y el caso se excluye de la comparación común para evitar mezclar procedimientos distintos.

## Ejecución

Desde la raíz del proyecto:

```r
source("analisis/ejecutar_validacion.R")
```

O desde terminal:

```bash
Rscript analisis/ejecutar_validacion.R
```

Para invalidar los checkpoints y recalcular:

```bash
Rscript analisis/ejecutar_validacion.R --forzar
```

La configuración reside en `config/decisiones_validacion_sarimax.R`. Los resultados se guardan en `salidas/validacion_cuatro_candidatos_sarimax/` y los checkpoints por origen en `salidas/validacion_checkpoint_cuatro_candidatos/`.

## Resultado de la validación ejecutada

La ejecución local registrada en `salidas/validacion_cuatro_candidatos_sarimax/resumen_ejecucion.csv` terminó sin fallos con 75 orígenes, horizonte 14, ambas ventanas, tres workers y cuatro candidatos. Las muestras comunes contienen 1.050 pronósticos por modelo en cada ventana.

En la evaluación completa, los SARIMAX presentan los menores MAE y RMSE globales en ambas ventanas. Al excluir los 25 orígenes del bloque de transición de restricciones de 2020, ETS obtiene los menores MAE y RMSE en ambas ventanas. Así, la ventaja de SARIMAX en la evaluación completa está asociada al comportamiento durante ese subperiodo y no se mantiene al evaluar los dos bloques restantes.

DM-HLN utiliza pérdida cuadrática, varianza HAC/Newey--West, ajuste HLN y valores p ajustados por Holm dentro de ventana y bloque. No hay comparaciones significativas tras Holm, ni con los tres bloques ni al excluir la transición de 2020. Los resultados no permiten afirmar que un SARIMAX sea estadísticamente superior al otro ni que supere de manera distinguible a ETS o al naive estacional.

La cobertura global SARIMAX está por debajo de los nominales (aproximadamente 59.6 % para el intervalo 80 % y 75.4 % para el 95 % en la ventana expansiva completa); ETS tiene mejor cobertura, aunque tampoco alcanza siempre los niveles nominales. Por ello, la selección final no debe considerar solo el error puntual.

**Limitación metodológica abierta:** `lambda = 0.68` se mantiene fijo en los orígenes. Antes de dar H5 por cerrado en sentido estricto, debe justificarse como valor externo preespecificado o reestimarse exclusivamente con el entrenamiento de cada origen y repetirse el backtest. Los órdenes y regresores también están fijados con base en las etapas previas, de modo que la validación es condicional a esa selección.