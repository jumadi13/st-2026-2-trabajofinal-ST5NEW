# Resultado de la revisión interactiva SARIMA

## Cierre de la selección

La bitácora incluida en el proyecto registra **27 candidatos válidos**, revisados en **9 tandas**. Se registraron **27 rechazos manuales**, sin aprobar un SARIMA. El estado de cierre queda como **`todos_rechazados`**.

La distribución de candidatos por tanda fue: 4, 4, 4, 4, 3, 2, 2, 2 y 2. En total, 27 modelos: 9 candidatos en D=0 y 18 en D=1. Los criterios AIC y BIC se interpretan dentro de cada rama D, nunca mediante un ordenamiento global entre ramas.

## Resultado de los diagnósticos

- Ajuste ML exitoso: 27 de 27.
- Raíces admisibles: 27 de 27.
- Parámetros con significancia conjunta según la regla aplicada en el proyecto: 24 de 27.
- Modelos que no superaron Ljung–Box: 27 de 27.
- Modelos que no superaron Jarque–Bera: 27 de 27.

La razón diagnóstica principal para no aprobar las especificaciones fue la autocorrelación residual: los 27 candidatos presentaron `ljung_box_ok = FALSE`. Esto no significa que fallaran las condiciones de raíces; en la bitácora los 27 presentaron raíces admisibles. Tampoco demuestra que cualquier SARIMA sea inadecuado en abstracto; la conclusión se limita al conjunto de especificaciones evaluado.

## Aclaración sobre los tres modelos mencionados anteriormente

Estos modelos **no fueron los tres primeros candidatos**. La bitácora muestra que fueron revisados en la **tanda 5**. Sus posiciones son rankings de BIC calculados por separado dentro de cada D:

| Modelo | Tanda | Posición por BIC dentro de D | BIC | AIC |
|---|---:|---:|---:|---:|
| `SARIMA(1,0,1)(0,0,0)[7]` | 5 | 9/9 (D=0) | 6823.538 | 6806.163 |
| `SARIMA(1,0,0)(2,1,1)[7]` | 5 | 9/18 (D=1) | 6384.230 | 6361.066 |
| `SARIMA(1,0,0)(1,1,2)[7]` | 5 | 10/18 (D=1) | 6386.336 | 6363.172 |

Por tanto, en la explicación y en el informe deben presentarse como **candidatos de la tanda 5, ubicados en posiciones tardías de sus respectivas listas**, y no como los tres primeros modelos que se probaron.

## Decisión metodológica y continuación

Se cierra la revisión SARIMA sin un modelo aprobado. No corresponde elegir uno por obligación ni ejecutar la detección final de atípicos o el backtesting como si existiera un SARIMA aceptado. El paso siguiente es desarrollar la etapa SARIMAX e incorporar la matriz de regresores del calendario colombiano que ya está disponible. La posible reducción de la autocorrelación residual es una hipótesis que debe comprobarse con los diagnósticos de SARIMAX; no se da por garantizada.

La próxima ejecución de `analisis/revisar_modelos.R` conserva la bitácora y las cachés compatibles, y registra también el estado formal `todos_rechazados` en `estado_revision.rds` y `estado_revision.csv`. Para reiniciar deliberadamente la revisión desde cero se mantiene el argumento `--reiniciar-decision`, que no debe usarse en esta continuación.
