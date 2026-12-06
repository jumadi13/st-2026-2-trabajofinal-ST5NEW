# Análisis de la serie diaria de incidentes viales de motocicleta

Repositorio del equipo **ST5NEW** para el análisis de la serie diaria de incidentes viales de motocicleta. Contiene los datos originales, las funciones del análisis, el documento Quarto y las salidas reproducibles.

## Estructura del proyecto

```text
st-2026-2-trabajofinal-ST5NEW/
|-- README.md
|-- _quarto.yml
|-- config/
|   |-- decisiones_analisis.R
|-- datos/
|   |-- incidentes_viales_motos.xlsx
|-- R/
|   |-- 00_lectura.R
|   |-- 01_transformacion.R
|   |-- 02_intervencion.R
|   |-- 03_integracion.R
|   |-- 04_identificacion.R
|   |-- 05_modelos.R
|   |-- 06_diagnostico.R
|   |-- 07_flujo_analisis.R
|   |-- 08_cache_resultados.R
|-- analisis/
|   |-- ejecutar_analisis.R
|-- informe/
|   |-- trabajo_final_series_tiempo.qmd
|   |-- Referencias.bib
|-- figs/
|-- salidas/
|-- st-2026-2-trabajofinal-ST5NEW.Rproj
```

## Requisitos

Se necesita R y Quarto. Las funciones utilizan los paquetes `readxl`, `forecast`, `urca`, `uroot`, `tsoutliers`, `TSA` y `knitr`:

```r
install.packages(c(
  "readxl", "forecast", "urca", "uroot", "tsoutliers", "TSA", "knitr"
))
```

La prueba HEGY para el periodo semanal requiere una versión de `uroot` que admita periodos estacionales impares. El proyecto utiliza rutas relativas y no requiere `setwd()` ni rutas absolutas.

## Flujo de análisis secuencial

El análisis dejó de ser una caja negra que ejecuta una rejilla fija de 96 modelos y luego repite búsquedas dentro de la detección de atípicos. Ahora se divide en dos ejecuciones, con una decisión explícita del analista entre ambas.

### Primera ejecución: identificación, candidatos y diagnósticos

Desde la raíz del repositorio:

```bash
Rscript analisis/ejecutar_analisis.R
```

La primera fase sigue este orden:

1. Lectura y transformación Box-Cox, estimada en el tramo anterior a la intervención conocida.
2. Integración inicial con HEGY, ADF y ACF/PACF.
3. Identificación preliminar por ACF, PACF y EACF.
4. Construcción de pares regulares \(p,q\) a partir de los vértices de triángulos no significativos de la EACF. La cobertura de cada triángulo queda exportada para auditar la decisión. La firma estacional de ACF/PACF limita por separado los órdenes \(P,Q\).
5. Decisión provisional sobre constante/deriva, usando el error estándar de la media con \(h=s+1\), o el estadístico t de la constante si el factor SW no es positivo. Con \(d+D\geq2\) no se incluye por defecto. Se puede fijar manualmente en `config/decisiones_analisis.R`.
6. Comparación CSS provisional sobre muestra común. El mejor BIC se reestima por ML y sirve de modelo de orden fijo para la intervención conocida y la detección preliminar.
7. Comparación de las cinco formas de intervención usando el mismo orden provisional del ruido y los regresores deterministas ya decididos. No se ejecuta `auto.arima()` para volver a seleccionar el ruido.
8. Detección preliminar de AO, IO, LS y TC con Chen-Liu sobre un único modelo provisional de orden fijo. Esta pasada permite corregir atípicos antes de volver a identificar.
9. Revisión de integración e identificación con la serie ajustada por los efectos preliminares y por la intervención conocida. La decisión de constante/deriva se vuelve a revisar porque \(d,D\) pueden cambiar.
10. Comparación final de candidatos restringidos por EACF: AIC y BIC se calculan en muestra común; solo el mejor por cada criterio se reestima por máxima verosimilitud exacta.
11. Diagnóstico de los dos finalistas en cuatro bloques de la clase 20: raíces, significancia de coeficientes, ACF/PACF y Ljung-Box, y normalidad mediante asimetría, curtosis y Jarque-Bera.

Al terminar, el proceso queda en estado `seleccion_pendiente`. Las tablas principales quedan en `salidas/`, en particular:

- `triangulos_eacf_finales.csv`: cobertura y tamaño de cada triángulo evaluado en la matriz EACF.
- `candidatos_eacf.csv`: modelos permitidos por los vértices EACF y las señales estacionales.
- `decision_constante.csv`: decisión provisional y final sobre constante/deriva.
- `comparacion_modelos.csv`: criterios CSS sobre muestra común.
- `finalistas_modelos.csv`: mejor modelo por BIC y mejor modelo por AIC.
- `diagnostico_finalistas.csv` y `finalista_*.csv`: resumen y detalle de raíces, parámetros, ACF/PACF, Ljung-Box y normalidad para cada finalista.
- `intervencion.csv`: comparación de respuestas para la intervención conocida.
- `atipicos_preliminares.csv`: atípicos preliminares usados para depurar la identificación.

No se escoge silenciosamente un modelo final. Revise los diagnósticos y decida cuál de los dos finalistas es más defendible.

### Decisión manual y segunda ejecución

Abra `config/decisiones_analisis.R` y escriba en `modelo_final` el nombre exacto del candidato elegido, copiado de `finalistas_modelos.csv` o `comparacion_modelos.csv`. Por ejemplo:

```r
modelo_final = "SARIMA(0,1,1)(0,1,1)[7]"
```

Guarde el archivo y vuelva a ejecutar:

```bash
Rscript analisis/ejecutar_analisis.R
```

La fase intermedia queda guardada en `salidas/etapa_seleccion_modelo.rds`. La segunda ejecución la recupera y no repite EACF ni la estimación CSS/ML de los candidatos. Solo entonces ejecuta la detección final de atípicos con el modelo escogido y con su orden SARIMA fijo. Si el ajuste fijo falla, el procedimiento informa el error y se detiene; no activa `auto.arima()` ni busca otros modelos de forma oculta.

En el mismo archivo de decisiones se pueden especificar, después de revisar los resultados anteriores:

- `pares_eacf`: reemplaza manualmente los pares regulares `(p,q)` sugeridos por EACF. Debe ser un `data.frame` con columnas `p` y `q`.
- `d_final` y `D_final`: permiten fijar el orden de integración después de revisar las pruebas ADF/HEGY y la ACF.
- `intervencion`: permite elegir manualmente entre `Ninguna`, `Abrupta permanente`, `Abrupta temporal`, `Gradual permanente` o `Gradual temporal`. Por defecto se usa la alternativa con menor AICc.
- `incluir_constante`: `NULL` aplica la regla de la clase 20 por SW o por t; `TRUE/FALSE` permite imponer manualmente la decisión cuando `d + D < 2`.
- `modelo_final`: selección explícita de uno de los dos finalistas por AIC/BIC.

### Recalcular todo

Para invalidar la fase intermedia y reconstruir el análisis desde cero:

```bash
Rscript analisis/ejecutar_analisis.R --forzar
```

La caché registra huellas de los datos, funciones, parámetros y versiones de paquetes. La versión metodológica se incrementó para evitar reutilizar resultados generados por el flujo anterior.

## Diagnóstico de residuos

Los dos finalistas se comparan con cuatro bloques de la clase 20:

1. Raíces AR y MA: causalidad y invertibilidad.
2. Significancia de los coeficientes estimados.
3. Autocorrelación residual: ACF/PACF y Ljung-Box en los múltiplos `s`, `2s` y `3s` que sean admisibles (mayores que los grados de libertad consumidos por ARMA), descontando los parámetros ARMA en el contraste.
4. Normalidad: asimetría, curtosis y Jarque-Bera.

La normalidad no es el único criterio de decisión. La ausencia de autocorrelación residual y las condiciones de raíces son centrales; la significancia de los coeficientes ayuda a juzgar parsimonia. La ACF/PACF se conserva como evidencia gráfica y no se reemplaza por Ljung-Box. La comprobación de sobreajuste se conserva como análisis complementario y se ejecuta sobre el modelo elegido.

## Renderizar el informe

El documento requiere que `modelo_final` ya esté definido en `config/decisiones_analisis.R` y que la segunda fase haya terminado:

```bash
quarto render informe/trabajo_final_series_tiempo.qmd --to html
```

Para generar PDF, Quarto debe tener una distribución LaTeX disponible:

```bash
quarto render informe/trabajo_final_series_tiempo.qmd --to pdf
```

El documento admite `fecha_corte` y `fecha_intervencion` como parámetros.

## Alcance pendiente

El análisis aborda la especificación y el diagnóstico dentro de la muestra. La validación de origen móvil, la cobertura empírica de intervalos, las pruebas de Diebold-Mariano y el análisis de sensibilidad deben desarrollarse antes de presentar el pronóstico como validado.
