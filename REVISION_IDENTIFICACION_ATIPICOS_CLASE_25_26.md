# Revisión de la identificación de atípicos según la clase 25–26

**Estado: identificación computacional verificada; revisión estadística y contextual documentada.**

## 1. Alcance y fuentes revisadas

Se revisó el ZIP completo del repositorio entregado el 08-12-2026, las salidas de la ejecución Chen–Liu registrada aproximadamente a las 15:32, los registros individuales, los CSV de candidatos y efectos finales, las dos series ajustadas provisionales y el calendario colombiano. Se contrastó el procedimiento con la clase 25–26, en particular las diapositivas 51–64 (tipos AO/IO/LS/TC y estadístico de detección), 66–70 (ciclo Chen–Liu), 73–76 (confusión entre tipos y falsas alarmas cercanas), 102–104 (errores frecuentes y resumen) y 97–100 (código R).

La clase establece que las observaciones atípicas se tratan como intervenciones de fecha desconocida: AO (pulso aditivo), IO (choque en la innovación que se propaga con la dinámica), LS (cambio de nivel) y TC (cambio temporal geométrico, con delta usual de 0.7). El procedimiento Chen–Liu reestima el modelo sobre la serie ajustada y estima finalmente los efectos en conjunto; no se declaran todos los pares fecha–tipo de una sola pasada.

## 2. Verificación de ejecución y resultados

| Indicador | SARIMAX MA estacional | SARIMAX AR estacional |
|---|---:|---:|
| Orden fijo | (1,1,1)(0,0,1)[7] | (1,1,1)(1,0,0)[7] |
| Candidatos localizados | 35 | 37 |
| Retenidos por control QR | 35 | 37 |
| Descartados por dependencia de rango | 0 | 0 |
| Efectos finales | 23 | 20 |
| Mínimo de `|t|` | 3.5202 | 3.5052 |
| Versión tsoutliers | 0.6.10 | 0.6.10 |

Los 43 efectos retenidos (23 + 20) cumplen individualmente el criterio final `|t| >= 3.5` en el ajuste conjunto con los once regresores de calendario. La matriz exógena conserva rango 11/11 en niveles y después de d=1; la condición escalada tras la diferencia es 4.8593. La tabla de efectos coincide con las tablas finales de los registros; la exportación antigua `comparacion_atipicos_ajuste_conjunto_desde_registros.csv` correspondía a una reconstrucción previa y se archivó, no se usa.

Las dos series ajustadas provisionales tienen 2435 filas, índices 1–2435 y fechas 2015-01-01 a 2021-08-31. Se verificó, para cada fila, `serie_boxcox_ajustada_provisional = serie_boxcox_original - efecto_atipicos`; el error numérico máximo fue inferior a 1.1e-13. La serie original no se reemplaza.

## 3. Núcleo estable y eventos dependientes del modelo

La comparación por pareja fecha–tipo identifica **19 intervenciones comunes del mismo tipo** en ambos candidatos. Se propone conservarlas como núcleo común provisional del tratamiento de atípicos. Los cinco pares fecha–tipo restantes (en cuatro fechas calendario) no deben fusionarse a la fuerza:

| Fecha | Tipo MA | Tipo AR | Decisión |
|---|---|---|---|
| 2020-07-24 | TC | IO | Fecha detectada por ambos, pero con tipo distinto. Son dos pares fecha–tipo dependientes del modelo; mantener ambas alternativas sin duplicar la fecha en una misma especificación. |
| 2020-07-27 | IO | — | Solo MA; conservar como sensibilidad dependiente del modelo. |
| 2021-01-12 | LS | — | Solo MA; coincide con retorno martes posterior a festivo, regresor que ya está en el modelo. Mantener como sensibilidad. |
| 2021-01-16 | TC | — | Solo MA; mantener como sensibilidad. |

El criterio de aceptación común no significa que el efecto tenga una causa externa demostrada. Significa que la detección y el tipo se mantienen al cambiar entre las dos estructuras SARIMAX finalistas. Los eventos exclusivos se conservan en los archivos específicos de cada candidato para la comparación posterior; no se incorporan al conjunto común antes de seleccionar/especificar el modelo que los soporta.

### Lista de las 19 parejas fecha–tipo comunes

| Fecha | Tipo |
|---|---|
| 2015-01-13 | IO |
| 2015-08-18 | AO |
| 2016-02-11 | AO |
| 2016-03-22 | LS |
| 2016-12-16 | TC |
| 2017-01-01 | AO |
| 2017-01-13 | LS |
| 2017-08-04 | AO |
| 2018-10-30 | TC |
| 2019-05-08 | TC |
| 2019-08-16 | AO |
| 2019-09-06 | AO |
| 2020-01-18 | LS |
| 2020-03-21 | LS |
| 2020-12-25 | LS |
| 2021-01-09 | TC |
| 2021-02-09 | AO |
| 2021-02-18 | IO |
| 2021-05-10 | LS |

## 4. Revisión de grupos cercanos y falsas alarmas

La clase (diapositivas 74–76) advierte que un mismo evento puede producir varias alarmas cercanas en una primera pasada. Por eso se debe seguir el resultado final después de ajustar y reestimar, no aceptar todos los candidatos localizados.

| Grupo | Candidatos iniciales relevantes | Qué permanece al final | Decisión |
|---|---|---|---|
| 23–26 dic 2015 | LS el 23 y 26 dic en ambos modelos | Ninguno | No aceptar: no sobreviven en la lista final conjunta. |
| 10–21 mar 2020 | LS 10-mar y TC 14-mar en ambos; LS 21-mar en ambos | Solo LS 21-mar | Aceptar únicamente el LS del 21-mar como efecto estadístico común. |
| 27-may 2020 | AO en la etapa inicial de ambos | Ninguno | No aceptar: no permanece en la lista final. |
| 15–18 jul 2020 | LS 15-jul, LS 16-jul, TC 17-jul e IO 18-jul en ambos | Ninguno de esos cuatro | No aceptar esas fechas; el ciclo Chen–Liu las deja fuera del conjunto final. |
| 24–27 jul 2020 | 24-jul (TC en candidatos MA; IO en AR) y 27-jul IO en ambos como candidato inicial | 24-jul queda en ambos con tipo distinto; 27-jul queda solo MA | 24-jul queda como fecha con tipo no resuelto; 27-jul se mantiene como sensibilidad MA. |
| 1–16 ene 2021 | Candidatos 1-ene TC (ambos), 2-ene IO (AR), 9-ene TC (ambos), 12-ene LS (ambos al inicio), 14-ene IO (AR), 16-ene TC (ambos al inicio) | 9-ene TC en ambos; 12-ene LS y 16-ene TC solo MA | Aceptar 9-ene como común; dejar 12 y 16 en sensibilidad MA; no aceptar 1, 2 ni 14-ene. |

No se asigna un motivo específico a los candidatos que desaparecen en el ciclo: se documenta únicamente que no forman parte de la tabla final. Eso evita atribuirles una causa no demostrada.

## 5. Coincidencias con el calendario colombiano

La matriz del calendario que se utilizó en la estimación contiene once columnas: seis indicadores de día de semana y cinco indicadores/eventos (festivo fijo, Ley Emiliani, Jueves Santo, Viernes Santo y retorno martes posterior a festivo). Los cuatro indicadores `dias_previos_semana_santa`, `puente_viernes_previo`, `vispera_navidad` y `vispera_ano_nuevo` fueron retirados durante el refinamiento, por lo que no forman parte de los once regresores finales.

Las coincidencias de las fechas finales con indicadores específicos del calendario son:

| Fecha | Tipo | Coincidencia | Estado del regresor |
|---|---|---|---|
| 2015-01-13 | IO | retorno_martes_posterior_festivo | Incluido: retorno_martes_posterior_festivo |
| 2015-08-18 | AO | retorno_martes_posterior_festivo | Incluido: retorno_martes_posterior_festivo |
| 2016-03-22 | LS | dias_previos_semana_santa; retorno_martes_posterior_festivo | Incluido: retorno_martes_posterior_festivo; retirado: dias_previos_semana_santa |
| 2017-01-01 | AO | festivo_fijo | Incluido: festivo_fijo |
| 2017-08-04 | AO | puente_viernes_previo | Retirado: puente_viernes_previo |
| 2019-08-16 | AO | puente_viernes_previo | Retirado: puente_viernes_previo |
| 2020-12-25 | LS | festivo_fijo | Incluido: festivo_fijo |
| 2021-01-12 | LS | retorno_martes_posterior_festivo | Incluido: retorno_martes_posterior_festivo |

Interpretación: las coincidencias con regresores que ya están incluidos (por ejemplo, retorno martes después de festivo o festivo fijo) no obligan a borrar el evento. El efecto de calendario recoge el patrón sistemático medio; Chen–Liu identifica una desviación adicional en una fecha concreta, condicionada a esos regresores. Para los puentes de 2017 y 2019, la variable general `puente_viernes_previo` fue retirada del modelo; las dos AO siguen siendo estadísticamente comunes, pero se etiquetan para revisión contextual por esa coincidencia. La coincidencia de 2016-03-22 con `dias_previos_semana_santa` también debe anotarse: esa columna fue retirada, mientras que `retorno_martes_posterior_festivo` sí permanece.

## 6. Tratamiento de 21 de marzo de 2020

El 21-03-2020 se documenta como intervención de cambio de nivel (LS) asociada temporalmente al inicio de la Cuarentena por la Vida en Medellín y Antioquia. Ambos SARIMAX identifican un LS común en esa fecha, con efectos -15.1682 (t=-10.3362) y -15.1143 (t=-9.9929), respectivamente, en la escala Box–Cox transformada.

La intervención se incorpora una sola vez en cada SARIMAX mediante un regresor escalón conocido. No se duplica como un segundo atípico LS desconocido en la misma fecha. La coincidencia contextual se documenta como interpretación del evento; el ajuste estadístico por sí solo no identifica de manera exclusiva todas sus causas.

## 7. Decisión operativa para cerrar la fase

1. **Núcleo común provisional aceptado:** las 19 parejas fecha–tipo retenidas por ambos modelos. Se usan como lista principal para la corrección estadística, siempre identificadas como efectos en escala Box–Cox y sin atribución causal automática.
2. **Sensibilidad específica del modelo:** los cuatro pares adicionales del modelo MA y el par IO del modelo AR se conservan por separado. En 2020-07-24 hay una fecha común con clasificación TC/IO discrepante; no duplicar ambos tipos en un mismo modelo.
3. **Candidatos no finales:** los eventos que aparecen en `*_candidatos_localizados.csv` pero no en `*_atipicos.csv` quedan como historial de detección y no se incorporan al efecto final.
4. **Serie original intacta:** las dos series ajustadas son provisionales y específicas de cada modelo. No sobrescribir la serie Box–Cox original. En validación, documentar si la evaluación se hace sobre observaciones originales y cómo se manejan las intervenciones conocidas/futuras.
5. **Comparación predictiva posterior:** mantener ambos SARIMAX como candidatos junto al ingenuo estacional y el suavizamiento exponencial. No se realizó validación predictiva en esta fase.

## 8. Limpieza de archivos del repositorio

- El CSV `comparacion_atipicos_ajuste_conjunto_desde_registros.csv` se trasladó a `historico_archivos_obsoletos/` porque corresponde a una exportación previa y no debe confundirse con la actual.
- El ZIP interno `salidas/identificacion_atipicos_sarimax_d1.zip` se retiró del repositorio: era una copia antigua de las salidas.
- Los registros TXT extensos se conservaron en `historico_registros_extensos_20261208_153211/` y se sustituyeron arriba por registros resumidos, sin impresión de los vectores completos de la serie ni de la matriz xreg.
- `R/06_diagnostico.R` se actualizó para que futuras ejecuciones impriman tablas compactas de coeficientes y normalicen la cabeza de la llamada guardada del ajuste final a `arima`, sin imprimir el objeto completo.
- Se añadió `analisis/normalizar_llamadas_atipicos.R` para normalizar las llamadas `fit0$call` y `fit$call` dentro de los RDS existentes, con copia de seguridad previa y sin reestimar Chen–Liu. Debe ejecutarse una vez desde RStudio para aplicar esa limpieza a los RDS ya generados.

## 9. Archivos vigentes

- `comparacion_atipicos_finalistas.csv`: comparación actual entre candidatos.
- `revision_manual_eventos_finales.csv`: tabla ampliada de los 24 pares fecha–tipo, con coincidencias de calendario y decisión de revisión.
- `revision_manual_candidatos_no_retenidos.csv`: candidatos iniciales que no permanecen en el ajuste conjunto final.
- `revision_manual_resumen_modelos.csv`: resumen de ejecución.
- `*_atipicos.csv`: efectos finales de cada candidato.
- `*_serie_ajustada_provisional.csv`: series específicas ajustadas provisionalmente.
- `*_resultado.rds` e `identificacion_atipicos_finalistas.rds`: objetos completos.

## 10. Criterio de cierre

La detección y la revisión de estabilidad/calendario quedan documentadas. Los 19 efectos comunes forman el conjunto de tratamiento principal provisional; los cinco eventos modelo-dependientes quedan como análisis de sensibilidad. El tratamiento externo/causal de 2020-03-21 no se da por demostrado. La fase de atípicos puede considerarse cerrada para pasar a la comparación predictiva, siempre que el informe final mantenga estas reservas y no confunda ajustes provisionales con observaciones reales.

**Nota técnica:** esta limpieza de documentación y archivos se hizo a partir de resultados R ya exportados; no se volvió a ejecutar Chen–Liu ni se reestimaron modelos.
