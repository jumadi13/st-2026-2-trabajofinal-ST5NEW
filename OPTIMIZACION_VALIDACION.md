# Diseño, reanudación y control de la validación predictiva

## Carga de cálculo

La etapa 6 compara cuatro candidatos en 75 orígenes, con horizonte de 14 días y dos esquemas de entrenamiento (expansivo y deslizante). En cada origen se reestiman los dos SARIMAX, se ejecuta Chen–Liu únicamente sobre el entrenamiento de cada uno, se estima ETS y se calcula el ingenuo estacional. Esto requiere un conjunto amplio de ajustes porque cada origen dispone de una muestra de entrenamiento distinta.

El cálculo se organiza por ventana y por origen. El proceso principal inspecciona los checkpoints antes de ejecutar cada ventana; solo se procesan los orígenes que no tengan un archivo íntegro con la firma vigente. Cada worker escribe únicamente el checkpoint de su origen.

## Controles para una comparación válida

- Los órdenes SARIMAX permanecen fijos; no se llama a `auto.arima` ni se hace nueva búsqueda de órdenes.
- Box–Cox usa el lambda fijado (0.68), no se vuelve a perfilar en cada origen.
- Los once regresores de calendario son determinísticos y se suministran para entrenamiento y horizonte futuro.
- El LS del 21/03/2020 solo se incorpora después de que esa fecha esté observada en el entrenamiento.
- Chen–Liu recibe exclusivamente los datos de entrenamiento y el orden SARIMAX fijo. Los efectos AO/IO/LS/TC retenidos se proyectan al horizonte utilizando `tsoutliers::outliers.effects()` y los polinomios AR/MA estimados en ese entrenamiento; luego se reincorporan a la media e intervalos Box–Cox antes de invertir la transformación.
- La serie objetivo de prueba permanece en conteos observados originales; no se ajusta con atípicos detectados usando el futuro. Los efectos de eventos detectados antes del origen se proyectan únicamente a partir del ajuste de entrenamiento.
- ETS e ingenuo estacional se mantienen como benchmarks univariados.
- Las métricas usan una muestra común de pares origen–fecha–horizonte en los cuatro candidatos. Los fallos TSO o de ajuste no se reemplazan silenciosamente por pronósticos sin ajuste.

## Checkpoints

Los checkpoints se guardan en:

`salidas/validacion_checkpoint_cuatro_candidatos/<firma>/expansiva/origen_001.rds`

`salidas/validacion_checkpoint_cuatro_candidatos/<firma>/deslizante/origen_001.rds`

La firma incorpora hashes de los datos, R scripts, funciones de validación, configuración y versiones de R y paquetes. Si se interrumpe el proceso, se vuelve a ejecutar el mismo comando y se recuperan los orígenes íntegros. El argumento `--forzar` elimina solo el checkpoint de la firma actual y recalcula desde el inicio; no elimina las cachés de las etapas 0–5.

## Paralelización

La ejecución predeterminada usa dos workers PSOCK, compatible con Windows. También están disponibles tres puntos de entrada funcionales:

- `Rscript analisis/ejecutar_validacion.R` — 2 workers.
- `Rscript analisis/ejecutar_validacion_3_workers.R` — 3 workers.
- `Rscript analisis/ejecutar_validacion_4_workers.R` — 4 workers.

Los tres ejecutan el mismo protocolo, los mismos candidatos, orígenes, ventanas, métricas y reglas de checkpoints; únicamente cambia el número de procesos paralelos. También pueden ejecutarse desde RStudio con `source()` desde la raíz del repositorio. Cada worker procesa orígenes independientes. Se limitan los hilos BLAS/OpenMP para evitar sobresuscripción.

El valor `n_workers` de `config/decisiones_validacion_sarimax.R` sigue siendo el predeterminado del ejecutor general, pero los lanzadores fijan temporalmente 2, 3 o 4 workers sin modificar ese archivo. El número de workers no forma parte de la firma estadística de los checkpoints: se puede cambiar entre lanzadores y reutilizar los resultados completos ya calculados. La cantidad usada queda registrada en `resumen_ejecucion.csv`.

## Salidas

En `salidas/validacion_cuatro_candidatos_sarimax/` se escriben pronósticos por ventana, métricas por horizonte y bloque, cobertura y amplitud de intervalos, comparaciones DM-HLN con Holm, sensibilidad sin el bloque de 2020, sensibilidad expansiva/deslizante, eventos detectados por Chen–Liu dentro de cada origen, fallos y el objeto RDS completo. Las figuras se guardan en `figs/validacion_cuatro_candidatos_sarimax/`.

La tabla `muestras_comunes.csv` distingue el número de claves origen–fecha–horizonte comunes del número de registros de pronóstico de los cuatro modelos. Junto con `resumen_fallos_modelos_tso.csv`, debe revisarse antes de interpretar las métricas. Si algún origen falla en un modelo, no entra en la muestra común de comparación. Cada contraste DM por bloque y horizonte tiene como máximo 25 orígenes; debido al solapamiento de pronósticos, DM-HLN se interpreta como evidencia complementaria y no como criterio único de selección.

## Estado de verificación

La ejecución realizada en el equipo del grupo quedó registrada con tres workers en `resumen_ejecucion.csv`: 75 orígenes completos, horizonte 14, ambas ventanas y cero fallos de pronóstico o Chen--Liu. Los lanzadores 2, 3 y 4 workers comparten protocolo y checkpoints; cambia solo el paralelismo. Se incorporaron exportaciones de sensibilidad sin el bloque 2020 para ambas ventanas, incluida la tabla DM-HLN deslizante y el archivo combinado.

La revisión actual se hizo en un entorno sin R/Rscript, de modo que los archivos R y el Quarto se modificaron y comprobaron estáticamente, pero no se reejecutó el backtest ni se renderizó el informe aquí. La reproducibilidad local debe probarse con R, Quarto y los paquetes indicados en el README. Permanece la limitación metodológica de `lambda = 0.68` fijo por origen, que debe resolverse antes de afirmar que se cumple estrictamente la regla de no fuga de información para Box--Cox.
