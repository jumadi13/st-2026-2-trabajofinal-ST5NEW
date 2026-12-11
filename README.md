# Análisis y pronóstico de incidentes viales de motocicleta

Este repositorio reúne el proceso de construcción de una serie diaria de incidentes viales de motocicleta, el estudio de su dependencia temporal y la comparación de métodos de pronóstico de corto plazo. El análisis combina la historia de la serie con variables del calendario colombiano y una intervención de cambio de nivel identificada en marzo de 2020.

## Datos y construcción de la serie

La información de entrada se encuentra en `datos/incidentes_viales_motos.xlsx`. Se conserva una observación por combinación única de radicado y fecha del incidente y se completa el calendario diario, incluyendo los días sin registros. La serie resultante comprende 2.435 días, desde el 1 de enero de 2015 hasta el 31 de agosto de 2021. El periodo estacional utilizado es semanal (`s = 7`).

## Decisiones de modelación

La transformación Box–Cox se estima a partir del perfil de verosimilitud en el periodo de referencia anterior a la intervención. La integración y la dinámica temporal se estudian mediante ADF, KPSS, HEGY, ACF, PACF y EACF. Las primeras especificaciones sin regresores de calendario no describieron adecuadamente toda la dependencia residual, por lo que se incorporó información exógena del calendario colombiano.

La matriz final conserva once regresores de calendario: `dia_lunes`, `dia_martes`, `dia_miercoles`, `dia_jueves`, `dia_viernes`, `dia_sabado`, `festivo_fijo`, `festivo_ley_emiliani`, `jueves_santo`, `viernes_santo` y `retorno_martes_posterior_festivo`. El 21 de marzo de 2020 se representa como intervención LS asociada al inicio de la Cuarentena por la Vida en Medellín y Antioquia. Esta fecha es el primer día calendario completo bajo la medida; su coincidencia contextual no se interpreta por sí sola como demostración causal. La intervención LS es un componente separado y no un duodécimo regresor de calendario.

Los dos modelos que se mantienen para la comparación predictiva son:

| Modelo | Especificación | Diferencias | Regresores de calendario |
|---|---|---|---:|
| SARIMAX-MA estacional | `(1,1,1)(0,0,1)[7]` | `d = 1`, `D = 0` | 11 |
| SARIMAX-AR estacional | `(1,1,1)(1,0,0)[7]` | `d = 1`, `D = 0` | 11 |

La detección Chen–Liu se ejecuta por separado para cada candidato, con el orden fijado. Se retuvieron 23 efectos en el modelo SARIMAX-MA y 20 en el SARIMAX-AR. Diecinueve pares fecha–tipo son comunes a ambos; las detecciones que dependen de la estructura se conservan de forma separada.

## Evaluación predictiva

La evaluación compara cuatro candidatos: SARIMAX-MA, SARIMAX-AR, ETS automático e ingenuo estacional semanal. Se utilizan 75 orígenes, organizados en tres bloques temporales, con un horizonte de 14 días. Cada origen se ejecuta con ventana expansiva y con ventana deslizante de 730 observaciones. Los parámetros dependientes de los datos, incluido Box–Cox, se estiman dentro del entrenamiento de cada origen.

En la muestra completa, los SARIMAX presentan los menores errores globales. Con ventana expansiva, el SARIMAX-AR alcanza MAE 16,57 y RMSE 22,70; el SARIMAX-MA obtiene MAE 16,60 y RMSE 22,75. ETS registra MAE 17,37 y RMSE 23,41. Con ventana deslizante, el SARIMAX-AR alcanza MAE 16,23 y RMSE 22,37; el SARIMAX-MA obtiene MAE 16,30 y RMSE 22,55; ETS registra MAE 17,14 y RMSE 23,54.

La sensibilidad que excluye los 25 orígenes de transición de 2020 cambia el orden: ETS obtiene los menores MAE y RMSE en ambas ventanas. Ninguna comparación Diebold–Mariano conserva significancia después del ajuste de Holm. Los intervalos SARIMAX presentan subcobertura: su cobertura empírica se sitúa alrededor del 59–60 % para el nivel nominal del 80 % y del 75–76 % para el 95 %.

## Productos de pronóstico

La aplicación local de Shiny se encuentra en `app/app.R`. Permite seleccionar entre ETS automático, SARIMAX-AR y SARIMAX-MA, así como definir fecha de corte y horizonte. La función común de reestimación está en `R/09_pronostico_operativo.R`.

El documento `informe/pronostico_parametrizado.qmd` genera informes HTML para cualquiera de las tres alternativas con los parámetros indicados. El informe principal, `informe/analisis_incidentes_motocicleta.qmd`, presenta el análisis de la serie, las decisiones de modelación y los resultados de la validación.

## Estructura del repositorio

```text
.
├── app/                 Aplicación Shiny local
├── R/                   Funciones de lectura, modelación y pronóstico
├── analisis/            Ejecutores y funciones auxiliares del flujo
├── config/              Decisiones y especificaciones de los modelos
├── datos/               Archivo original de incidentes
├── figs/                Gráficos de diagnóstico y validación
├── informe/             Informes Quarto, PDF y bibliografía
└── salidas/             Cachés, tablas, diagnósticos y resultados
```

Los resultados completos de validación se encuentran en `salidas/validacion_cuatro_candidatos_sarimax/`. Los objetos y tablas de diagnóstico de los modelos se conservan en sus respectivas carpetas dentro de `salidas/`.

## Requisitos

Se necesita R, RStudio y Quarto. Los paquetes principales son:

```r
install.packages(c(
  "readxl", "forecast", "urca", "uroot", "TSA", "tsoutliers",
  "knitr", "ggplot2", "shiny"
))
```

Quarto se instala por separado desde su sitio oficial. El proyecto utiliza rutas relativas; para ejecutar los comandos, abra `st-2026-2-trabajofinal-ST5NEW.Rproj` o sitúese en la raíz del repositorio.

## Ejecución del análisis

El flujo de lectura, transformación, identificación y construcción de la serie se ejecuta con:

```r
source("analisis/ejecutar_analisis.R")
source("analisis/revisar_modelos.R")
```

La estimación y revisión de los modelos SARIMAX se realizan con:

```r
source("analisis/ejecutar_sarimax.R")
source("analisis/revisar_sarimax.R")
source("analisis/ejecutar_refinamiento_sarimax.R")
source("analisis/identificar_atipicos_sarimax.R")
```

Para exportar los diagnósticos residuales de los dos candidatos a partir de la caché, sin volver a estimarlos:

```r
source("analisis/exportar_diagnosticos_refinamiento.R")
```

La evaluación con orígenes móviles se ejecuta desde un único punto de entrada:

```r
source("analisis/ejecutar_validacion.R")
```

Para generar el informe analítico:

```bash
quarto render informe/analisis_incidentes_motocicleta.qmd --to html
```

Para iniciar la aplicación Shiny:

```r
shiny::runApp("app")
```

Un ejemplo de render parametrizado, con ETS automático, corte al 31 de agosto de 2021 y horizonte de 14 días, es:

```bash
quarto render informe/pronostico_parametrizado.qmd -P fecha_corte:2021-08-31 -P horizonte:14 -P modelo:ETS_automatico
```

Los identificadores de los otros modelos son `SARIMAX_AR_estacional` y `SARIMAX_MA_estacional`.

## Alcance de los resultados

La evaluación predictiva es condicional a las estructuras SARIMAX y a los regresores seleccionados antes del backtest; no vuelve a seleccionar órdenes y variables dentro de cada origen. Los contrastes Diebold–Mariano se calculan por bloque y horizonte, con un máximo de 25 orígenes en cada comparación, por lo que su potencia es limitada. Por último, la subcobertura empírica de los intervalos SARIMAX debe tenerse presente al interpretar la incertidumbre de los pronósticos.
