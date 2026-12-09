# Correccion del error de alineacion de residuos

## Causa

La comprobacion comparaba dos vectores construidos con reglas distintas:

- `residuos_diagnostico()` elimina primero las primeras `d + sD` posiciones del vector devuelto por `residuals(modelo)` y solo despues elimina los valores no finitos.
- La version anterior de `alinear_residuos_ajustados()` conservaba todos los residuos finitos y no aplicaba esa exclusion inicial cuando el objeto tenia la longitud completa.

Para los finalistas actuales, `d = 1` y `D = 0`, por lo que el diagnostico excluye la primera posicion del vector de residuos. La version anterior podia comparar un residuo adicional y, por tanto, detenerse aunque el vector guardado se hubiera construido correctamente.

## Correccion

La nueva `alinear_residuos_ajustados()` reproduce exactamente el orden de operaciones de `residuos_diagnostico()`:

1. Obtiene `residuals(modelo)` y sus indices temporales.
2. Elimina las primeras `d + sD` posiciones, antes de filtrar `NA`/`Inf`.
3. Elimina los residuos no finitos.
4. Compara los residuos reconstruidos con `diagnostico$residuos`.
5. Busca los valores ajustados mediante los mismos indices temporales.
6. Detiene la exportacion si falta algun valor ajustado o si la comprobacion numerica no coincide.

No usa `tail()`, no vuelve a estimar modelos y no cambia los resultados estadisticos almacenados.

## Ejecucion

Desde la raiz del proyecto, ejecutar:

```r
source("analisis/exportar_diagnosticos_refinamiento.R")
```

La salida debe incluir dos tablas de parejas fecha-residuo-ajustado y `verificacion_alineacion_temporal.csv`. Para cada modelo debe informarse el mismo numero de residuos que contiene su diagnostico guardado. Con la estructura actual (2435 observaciones originales y una posicion inicial excluida), se esperan 2434 parejas, sujetas a que el objeto cargado conserve esas dimensiones.

Esta correccion de codigo aun debe ejecutarse en el R local del proyecto. No se afirma que los nuevos PDF hayan sido regenerados en este entorno.
