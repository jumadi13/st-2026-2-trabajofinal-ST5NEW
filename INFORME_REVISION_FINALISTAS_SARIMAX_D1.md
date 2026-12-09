# Revisión de los dos finalistas SARIMAX con d = 1 y D = 0

**Estado:** revisión documental de los resultados almacenados en el ZIP.  
**Modelos:** SARIMAX(1,1,1)(0,0,1)[7] y SARIMAX(1,1,1)(1,0,0)[7].  
**Muestra:** 2.435 observaciones diarias, del 2015-01-01 al 2021-08-31; los diagnósticos almacenados contienen 2.434 residuos.

## 1. Conclusión ejecutiva

Los resultados no justifican elegir estadísticamente uno de los dos modelos como definitivo. Ambos tienen raíces admisibles, los tres contrastes Ljung-Box registrados no rechazan ruido blanco al 5 %, los parámetros dinámicos y los once regresores conservados son significativos según los contrastes aproximados almacenados, y ambos rechazan normalidad de forma contundente. Las diferencias entre modelos son minúsculas y se reparten entre criterios: el modelo con MA estacional obtiene AIC/BIC ligeramente menores, mientras el de AR estacional obtiene valores Jarque-Bera apenas menores y mejores p-valores Ljung-Box en los rezagos 14 y 21.

**Decisión recomendada: mantener ambos como co-finalistas y no declarar todavía un modelo definitivo.** La elección debe resolverse en la validación predictiva fuera de muestra, con el mismo horizonte, las mismas fechas y el mismo conjunto de variables exógenas disponibles. Esta decisión evita convertir diferencias numéricas irrelevantes en una preferencia metodológica artificial.

## 2. Comparación de ajuste

| Criterio | MA estacional | AR estacional | Diferencia absoluta |
|---|---:|---:|---:|
| AIC ML | 12439.02098 | 12439.02268 | 0.001697 |
| BIC ML | 12525.98035 | 12525.98205 | 0.001697 |

La diferencia de AIC y BIC es de aproximadamente 0.0017. Es prácticamente nula; ambos criterios dan una ventaja numérica, no sustantiva, al modelo con MA estacional. No debe confundirse el orden de los decimales con una mejora real de ajuste.

## 3. Raíces AR y MA

Las raíces se reconstruyeron a partir de los coeficientes dinámicos exportados y los polinomios AR/MA de cada especificación, siguiendo la convención del proyecto. La condición de estacionariedad/invertibilidad es que los módulos sean mayores que uno.

| Modelo | Módulo mínimo AR | Módulo mínimo MA | Resultado |
|---|---:|---:|---|
| SARIMAX(1,1,1)(0,0,1)[7] | 14.726791 | 1.206850 | Estacionario e invertible |
| SARIMAX(1,1,1)(1,0,0)[7] | 1.480867 | 1.206738 | Estacionario e invertible |

En el primer modelo, el módulo AR corresponde a la raíz no estacional y las raíces MA tienen módulos 1.206850 (no estacional) y 1.480857 (estacional). En el segundo, las raíces AR tienen módulos 14.670447 (no estacional) y 1.480867 (estacional), mientras la raíz MA no estacional tiene módulo 1.206738. Todas son mayores que uno. Las pequeñas diferencias entre ambos modelos no son materialmente relevantes. El detalle de cada raíz se encuentra en `comparacion_raices_d1.csv` y en los archivos individuales `*_raices.csv`.

## 4. Parámetros dinámicos y regresores

En ambos modelos los tres parámetros dinámicos son significativos al 5 % usando los errores estándar y p-valores aproximados del diagnóstico almacenado:

| Componente | Modelo MA estacional | Modelo AR estacional |
|---|---:|---:|
| AR(1) | 0.067903 (p=0.01078) | 0.068164 (p=0.01063) |
| MA(1) | -0.828604 (p numérico = 0) | -0.828680 (p numérico = 0) |
| Estacional | SMA(1) = 0.064034 (p=0.001967) | SAR(1) = 0.064031 (p=0.002018) |

El p-valor numérico 0 del MA(1) es un subdesbordamiento de la representación numérica, no una probabilidad literalmente igual a cero. Los once regresores exógenos son significativos en ambos modelos según la aproximación normal utilizada en el proyecto. La estimación de dichos efectos es casi idéntica entre especificaciones.

## 5. ACF y PACF de residuos

En los dos modelos, el rezago 2 es el único que supera marginalmente las bandas puntuales de referencia tanto en ACF como en PACF:

| Medida en rezago 2 | MA estacional | AR estacional | Banda aproximada |
|---|---:|---:|---:|
| ACF | 0.039978 | 0.040066 | aproximadamente ±0.039728 |
| PACF | 0.039975 | 0.040062 | aproximadamente ±0.039728 |

La excedencia es de unas pocas diezmilésimas. Es una señal débil, muy cercana al límite, y se examinan múltiples rezagos. Por ello no debe interpretarse aisladamente como evidencia concluyente de una mala especificación. Sí conviene dejarla registrada y revisarla de nuevo en los diagnósticos de la muestra de validación.

En los restantes rezagos exportados (1 a 21) no se detectan excedencias de las bandas en las tablas actuales. Los gráficos ACF/PACF extendidos hasta 56 rezagos se regenerarán al ejecutar el exportador corregido.

## 6. Ljung-Box

| Rezago | p-valor MA estacional | p-valor AR estacional |
|---:|---:|---:|
| 7 | 0.066976 | 0.066544 |
| 14 | 0.224773 | 0.226626 |
| 21 | 0.434990 | 0.438173 |

Los seis valores p son superiores a 0.05, pero el contraste de rezago 7 está relativamente cerca del umbral. El modelo MA estacional es apenas mejor en el rezago 7; el AR estacional es apenas mejor en los rezagos 14 y 21. La ventaja cambia según el rezago y las diferencias son pequeñas. No se demuestra independencia general: solo que estos contrastes concretos no rechazan la hipótesis nula al 5 %.

La corrección por grados de libertad usa tres parámetros ARMA dinámicos (`p+q+P+Q = 3`), por lo que los grados de libertad son 4, 11 y 18 en los rezagos 7, 14 y 21, respectivamente.

## 7. Normalidad y gráficos

| Medida | MA estacional | AR estacional |
|---|---:|---:|
| Asimetría | 0.116772 | 0.116555 |
| Curtosis | 3.821549 | 3.820595 |
| Jarque-Bera | 73.9820 | 73.8026 |
| p-valor | 8.610e-17 | 9.418e-17 |

Los dos modelos rechazan normalidad. La asimetría es pequeña y positiva, mientras que la curtosis supera tres, lo que apunta a colas más pesadas que las de una normal. Los gráficos Q-Q existentes muestran desviaciones en las colas, en particular en los extremos. Esto es coherente con Jarque-Bera.

El rechazo de normalidad no invalida automáticamente pronósticos puntuales. Sí debe tratarse como limitación al construir e interpretar intervalos gaussianos y al realizar inferencia que dependa de normalidad.

## 8. Alineación temporal: corrección aplicada al código

El exportador anterior convertía los residuos a vector numérico, perdía sus índices temporales y utilizaba `tail()` para igualar longitudes con los valores ajustados. Igualar longitudes no prueba correspondencia temporal.

Se corrigió el flujo de dos maneras:

1. `R/06_diagnostico.R` incorpora `alinear_residuos_ajustados()`, que cruza los índices temporales de residuos y valores ajustados con la serie y las fechas originales. Si recibe vectores simples con longitudes incompatibles o índices no mapeables, se detiene; no adivina el desplazamiento.
2. `analisis/exportar_diagnosticos_refinamiento.R` ahora carga también `salidas/fase_etapas_0_3.rds`, recupera `base$datos$fechas`, verifica que los residuos alineados coincidan con los residuos almacenados en el diagnóstico, exporta un CSV con `indice`, `fecha`, `residuo` y `valor_ajustado`, y dibuja los residuos frente a fechas reales.

También se añadió `tabla_raices_diagnostico()` y el exportador genera tablas explícitas de raíces. Se añadieron comparaciones conjuntas de ACF/PACF, parámetros dinámicos y raíces.

**Importante sobre ejecución:** el código corregido quedó incorporado al proyecto, pero en este entorno no hay `R`/`Rscript`. Por ello no fue posible ejecutar el script ni reemplazar de forma verificada los PDF antiguos. Los PDF actualmente incluidos en el ZIP son los que venían en el archivo recibido; el gráfico residuos-vs-ajustados de esa versión no debe usarse para conclusiones hasta regenerarlo con el script corregido.

## 9. Decisión y siguiente paso

- Mantener los dos modelos como co-finalistas por ahora.
- No modificar `D = 0`, no añadir deriva y no cambiar las once variables exógenas en esta etapa.
- No ejecutar todavía detección de valores atípicos.
- Ejecutar el exportador corregido en R desde la raíz del proyecto:

```r
source("analisis/exportar_diagnosticos_refinamiento.R")
```

- Verificar `verificacion_alineacion_temporal.csv` y los dos archivos `*_residuos_ajustados_fecha.csv`. Solo si la verificación termina sin error deben considerarse válidos los nuevos gráficos de residuos frente a ajustados.
- Resolver la selección final con validación predictiva fuera de muestra, usando el mismo periodo de evaluación y covariables conocidas para ambos modelos.

## Archivos nuevos de comparación

- `comparacion_modelos_d1.csv`
- `comparacion_acf_pacf_d1.csv`
- `comparacion_parametros_dinamicos_d1.csv`
- `comparacion_raices_d1.csv`

Los resultados se basan en los CSV/RDS/PDF del proyecto recibido; las raíces incluidas se calcularon a partir de los coeficientes dinámicos exportados y los polinomios del código del proyecto.


## Decisión posterior: conservar ambos candidatos y avanzar a identificación de atípicos (8-dic-2026)

Se mantiene la decisión de no escoger todavía un ganador entre los dos co-finalistas SARIMAX. Ambos se conservarán como candidatos para la comparación posterior conjunta con el ingenuo estacional y el modelo de suavizamiento exponencial. La validación predictiva no se realiza en esta fase.

Se mantiene Box–Cox con `lambda = 0.68`; no se reestima la transformación ni se abre una etapa adicional de modelación de varianza. La posible heterocedasticidad residual se registra como limitación de los ajustes actuales y no altera por ahora la decisión de conservar ambos candidatos.

El siguiente proceso es una identificación Chen–Liu independiente para cada co-finalista, exclusivamente para evaluar la estabilidad de los eventos detectados entre las dos estructuras. Se utiliza el orden SARIMA fijo de cada modelo y los mismos once regresores exógenos finales. Las series corregidas se guardan como provisionales; no reemplazan la serie original ni se usan aún en la validación de pronósticos.

El control QR de dependencia lineal se realiza sobre la matriz conjunta de regresores fijos y efectos candidatos después de aplicar las diferencias del modelo (`d=1`, `D=0`, `s=7`). En la matriz calendario de once columnas, el rango se mantiene completo después de la primera diferencia. Este control y el algoritmo Chen–Liu deben verificarse en la instalación local de R antes de aceptar los eventos.

El script de ejecución es `analisis/identificar_atipicos_sarimax.R`; el protocolo y las cautelas se describen en `ETAPA_IDENTIFICACION_ATIPICOS_SARIMAX.md`.
