# Corrección: mapeo de coeficientes y matriz de covarianzas en el refit conjunto

## Error observado

La ejecución anterior de Chen–Liu se detenía en ambos modelos con:

`No fue posible recuperar coeficientes y errores estandar del ajuste conjunto.`

La rutina final intentaba recuperar coeficientes y errores estándar exclusivamente por coincidencia de nombres entre `colnames(xreg_atipicos_final)`, `names(coef(fit))` y `rownames(fit$var.coef)`. Esa condición es demasiado estricta para `stats::arima`: `var.coef` se organiza en el orden de los parámetros libres indicado por `fit$mask`, y sus dimnames no deben utilizarse como única fuente para reconstruir las posiciones.

## Corrección

En `R/06_diagnostico.R`, el refit final ahora recupera las posiciones de los coeficientes usando la estructura documentada de `stats::arima`:

1. `fit$arma[1:4]` proporciona los órdenes AR, MA, SAR y SMA; su suma es el número de parámetros dinámicos.
2. Después aparecen los coeficientes de los regresores `xreg` en el mismo orden de columnas de la matriz suministrada.
3. Las columnas de calendario se cuentan primero y las intervenciones después.
4. `fit$mask` identifica las posiciones libres correspondientes a las filas/columnas de `var.coef`.
5. Se comprueban las dimensiones de `coef`, `mask` y `var.coef`, la existencia de errores estándar finitos y positivos y que todos los índices estén dentro del rango.

La extracción por posición solo se acepta cuando estas comprobaciones estructurales son consistentes. Si no lo son, el script se detiene con un mensaje que informa las dimensiones observadas; no fuerza coincidencias ni produce tablas o series ajustadas dudosas.

## Qué no cambia

- Los órdenes SARIMAX de los dos candidatos.
- Las once variables exógenas de calendario.
- `d = 1`, `D = 0` y periodo semanal `s = 7`.
- El método ML y el umbral de Chen–Liu.
- La serie original, las cachés y los RDS del refinamiento.
- No se ejecuta `auto.arima()` ni una búsqueda de órdenes.

## Estado

Corrección estática incorporada. Debe ejecutarse en R local para confirmar que el ajuste final conjunto devuelve los coeficientes/errores estándar, que todos los eventos retenidos cumplen `|t| >= 3.5`, y que las series ajustadas se construyen con calendario + intervenciones.

## Protección contra salidas antiguas

También se actualizó `analisis/identificar_atipicos_sarimax.R`: antes de una nueva ejecución, los CSV, RDS y registros previos de ambos candidatos se mueven a una subcarpeta `historico_ejecuciones_anteriores_<fecha_hora>`. De este modo, si el intento actual falla, los resultados antiguos quedan preservados pero no se confunden con la ejecución nueva.
