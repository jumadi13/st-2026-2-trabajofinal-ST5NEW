# Corrección de validación de orden ARIMA en Chen–Liu

## Causa del error

El script almacenaba cada especificación en seis componentes (`p,d,q,P,D,Q`). En cambio, `forecast::arimaorder(modelo)` devuelve siete (`p,d,q,P,D,Q,m`), donde `m` es el periodo estacional. Para estos modelos, el valor observado terminaba en `...,7`.

El control anterior comparaba un vector de longitud 7 con otro de longitud 6 mediante `identical()`. Por eso rechazaba ambos objetos RDS aunque sus órdenes fueran los esperados. No era evidencia de que el modelo se hubiera guardado con un orden diferente.

## Corrección

La validación ahora compara el vector completo esperado `c(spec$orden, periodo)`, es decir, los seis órdenes del modelo más `m=7`. También informa por separado el orden observado y el esperado si existiera una discrepancia real.

No se modificaron los RDS, los modelos, la serie, la transformación Box–Cox ni los regresores. No se ejecutó Chen–Liu durante esta corrección.

## Próximo paso

Desde la raíz del proyecto, ejecutar nuevamente:

```r
source("analisis/identificar_atipicos_sarimax.R")
```

La ejecución debe superar el control de orden para ambos co-finalistas y continuar con las validaciones restantes. No se afirma que Chen–Liu haya terminado hasta revisar la nueva salida de R.
