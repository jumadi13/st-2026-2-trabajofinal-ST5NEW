# Auditoría del proyecto frente a los hitos H1–H5

**Proyecto revisado:** `st-2026-2-trabajofinal-ST5NEW`  
**Fuentes de evaluación:** `trabajo-final.pdf` y `guia-trabajo-final.pdf`, curso Series de Tiempo Univariadas, UNAL Medellín, semestre 2026-II.  
**Alcance:** revisión de los archivos contenidos en el ZIP recibido. No se recibió la rúbrica analítica completa ni el directorio `.git` del repositorio.

## Dictamen ejecutivo

El proyecto tiene una base técnica importante y la validación predictiva de la etapa 6 ya cuenta con una ejecución local completa. Sin embargo, **no se puede declarar que todos los hitos H1–H5 estén completos** con la evidencia disponible en este repositorio.

- **H1–H3:** no están evidenciados en el documento principal ni en documentos separados dentro del ZIP. Faltan problema/pregunta y objetivos formales, así como la revisión de literatura estructurada.
- **H4:** avance sustancial en marco teórico, modelación y diagnóstico, pero falta cerrar el pronóstico final puntual y por intervalos (incluida la comparación gaussiana–bootstrap) y documentar mejor la fuente/corte de los datos. El historial de Git no puede verificarse porque el ZIP no contiene `.git`.
- **H5:** la ejecución numérica satisface las piezas principales de origen móvil, cobertura, DM y sensibilidad. Queda una advertencia metodológica importante: `lambda = 0.68` se mantiene fijo en todos los orígenes, aunque la guía pide estimar Box–Cox con el entrenamiento disponible en cada origen, salvo justificación ex ante de que el valor es externo y no se estimó usando información futura.

La conclusión es que el proyecto va avanzado en el núcleo técnico, pero debe completar primero los elementos de investigación y resolver la cuestión de Box–Cox antes de considerar H1–H5 cerrados.

## Revisión por hito

### H1 — Tema, pregunta preliminar y usuario

**Estado: no evidenciado en el ZIP.**

El QMD comienza con una introducción general a la serie y al análisis, pero no contiene un apartado formal de planteamiento del problema, una pregunta de investigación en una sola oración ni la identificación explícita del usuario y la decisión concreta que utilizaría el pronóstico.

**Qué falta:**

1. Contextualizar la decisión que se busca apoyar con el pronóstico de incidentes diarios de motocicleta.
2. Identificar un usuario concreto (por ejemplo, una dependencia encargada de seguridad vial o planeación), sin atribuirle decisiones que no se hayan verificado con ese actor.
3. Formular una pregunta empírica, delimitada, falsable, con horizonte, métrica y referente.
4. Justificar qué cambia si el modelo mejora y qué ocurre si no mejora.

No se concluye que el grupo nunca haya preparado H1; solo que no se puede acreditar con los archivos recibidos.

### H2 — Pregunta definitiva y objetivos

**Estado: no evidenciado en el ZIP.**

No se encontró en el QMD una sección titulada o equivalente a pregunta definitiva, objetivo general y objetivos específicos. Tampoco hay una matriz de trazabilidad que relacione objetivos con tablas, figuras o resultados.

**Qué falta:**

- Una pregunta definitiva coherente con el diseño realmente ejecutado: pronóstico diario a 14 días, frente a ETS y naive estacional, evaluado con métricas de error y cobertura.
- Un objetivo general con un solo verbo en infinitivo, que refleje la pregunta.
- Entre tres y cinco objetivos específicos verificables, cada uno con un resultado identificable.
- Matriz interna de trazabilidad para comprobar que no haya resultados sin objetivo ni objetivos sin producto.

La pregunta final debe decidirse antes de redactar las conclusiones del trabajo; no conviene adaptar retrospectivamente la pregunta para que parezca que un candidato “ganó”.

### H3 — Revisión de literatura y archivo bibliográfico

**Estado: parcial; falta la revisión como elemento académico.**

Existe `informe/Referencias.bib`, con 29 entradas y 11 claves citadas en el QMD. La existencia del archivo es positiva, pero el QMD no contiene una sección de revisión de literatura con criterios de inclusión/exclusión, tabla comparativa ni párrafo de brecha. La presencia de referencias teóricas de Box–Cox, ARIMA, pruebas unitarias y DM no sustituye por sí sola una revisión de estudios empíricos del pronóstico de series de incidentes viales o de series del mismo dominio.

**Qué falta:**

1. Seleccionar entre ocho y doce fuentes pertinentes al dominio y clasificarlas; verificar que al menos cuatro sean publicaciones arbitradas o documentos institucionales de trabajo.
2. Declarar cómo se buscaron e incluyeron las fuentes.
3. Construir la tabla comparativa solicitada: datos/variable/frecuencia/periodo, método, horizonte, métrica y resultado reportado. Escribir “no reporta” cuando corresponda.
4. Cerrar con una brecha real: qué se ha establecido, qué no resuelve la literatura y qué aporta este trabajo mediante comparación, cobertura y pruebas DM.
5. Revisar las 29 entradas del `.bib`: mantener las usadas y añadir las fuentes empíricas faltantes; retirar entradas que no se citen o no se utilicen.

### H4 — Marco teórico y solución hasta el diagnóstico

**Estado: parcial, con avance técnico considerable.**

**Evidencia presente:**

- El QMD contiene un marco teórico específico: Box–Cox, integración regular y estacional, HEGY, ADF/KPSS, ACF/PACF, EACF, SARIMA/SARIMAX, intervenciones, atípicos y diagnóstico.
- Hay tabla de notación, ahora ampliada para incluir horizonte, error, MASE, métricas y contraste DM.
- Se documentan las decisiones de integración e identificación, estimación CSS/ML, criterios de información, raíces, residuos y selección de co-finalistas.
- Las etapas SARIMAX, el análisis Chen–Liu y las funciones se mantienen fuera del documento en scripts del repositorio.

**Pendientes para cerrar H4 y el elemento 6 del informe:**

1. Incorporar el pronóstico puntual final para el horizonte que se establezca en la pregunta de investigación.
2. Presentar intervalos gaussianos, declarar y verificar sus supuestos, y compararlos con una banda de bootstrap de residuos.
3. Precisar fuente oficial, URL o referencia de descarga, definiciones operativas de “incidente” y “radicado”, reglas de deduplicación, fecha de corte y covariable incorporada. El ZIP contiene el archivo Excel, pero la documentación consultada todavía marca la URL y algunas definiciones como pendientes.
4. Revisar que cada símbolo usado aparezca en la tabla de notación y que cada resultado teórico tenga supuestos y referencia localizable.
5. Asegurar que el texto muestre la evolución de candidatos y justifique las decisiones, no solo la especificación final.

**Control de versiones:** el ZIP no incluye `.git`. Por eso no se puede comprobar si el repositorio remoto tiene las veinte confirmaciones informativas distribuidas en el tiempo que exige el enunciado. Se necesita revisar el repositorio GitHub o entregar una copia que conserve el historial.

### H5 — Validación completa

**Estado: ejecución numérica completa; conformidad metodológica pendiente de resolver por Box–Cox.**

La ejecución local registrada en `salidas/validacion_cuatro_candidatos_sarimax/resumen_ejecucion.csv` confirma:

- Estado: completada sin fallos.
- 75 orígenes: tres bloques de 25.
- Horizonte: 14 días.
- Dos esquemas: ventana expansiva y deslizante de 730 días.
- Cuatro candidatos: SARIMAX-MA, SARIMAX-AR, ETS automático y naive estacional semanal.
- 1.050 pronósticos por modelo en cada ventana y 4.200 registros comparables por ventana.
- 75 de 75 orígenes comunes y cero fallos reportados de pronóstico o Chen–Liu.

**Resultados de la evaluación completa:**

| Ventana | Modelo | MAE | RMSE | MASE |
|:--|:--|--:|--:|--:|
| Expansiva | ETS | 17.258 | 23.322 | 1.265 |
| Expansiva | Ingenuo estacional | 19.994 | 26.447 | 1.466 |
| Expansiva | SARIMAX MA estacional | 16.519 | 22.657 | 1.212 |
| Expansiva | SARIMAX AR estacional | 16.518 | 22.653 | 1.212 |
| Deslizante | ETS | 17.420 | 23.803 | 1.282 |
| Deslizante | Ingenuo estacional | 19.994 | 26.447 | 1.473 |
| Deslizante | SARIMAX MA estacional | 16.613 | 22.870 | 1.225 |
| Deslizante | SARIMAX AR estacional | 16.605 | 22.811 | 1.225 |

Los SARIMAX presentan menor error puntual global en la evaluación completa. Sus diferencias entre sí son diminutas. Las métricas por horizonte y las curvas MASE/RMSE están exportadas; la lectura añadida al QMD señala el crecimiento del error con el horizonte y el cambio de ventaja entre métodos.

**Cobertura:** las coberturas globales de los SARIMAX en ventana expansiva son aproximadamente 59.6 % para el nominal 80 % y 75.4 % para el nominal 95 %. Existe subcobertura importante. ETS también queda por debajo de los nominales, pero presenta mayor cobertura que SARIMAX. El informe debe describir esta limitación sin presentar los intervalos como bien calibrados.

**Diebold–Mariano:** se comparan los seis pares de los cuatro candidatos, incluyendo los dos referentes requeridos (ETS y naive estacional). La implementación utiliza pérdida cuadrática, HAC/Newey–West, corrección HLN y Holm. En la evaluación completa hay 252 comparaciones por ventana; ninguna permanece significativa después de Holm. No rechazar no significa demostrar igualdad, dado que cada comparación bloque–horizonte utiliza como máximo 25 orígenes.

**Sensibilidad:** se evalúan dos dimensiones requeridas por la guía: (i) ventana expansiva frente a deslizante; y (ii) exclusión del bloque de transición de restricciones de 2020. La exclusión corresponde a los 25 orígenes de 09/03/2020 a 02/04/2020 y sus objetivos de 10/03/2020 a 16/04/2020; no equivale a borrar toda observación de 2020.

Al excluir ese bloque, ETS obtiene los menores errores globales en ambas ventanas:

| Ventana | Modelo | MAE | RMSE | MASE |
|:--|:--|--:|--:|--:|
| Expansiva | ETS | 13.159 | 15.750 | 0.971 |
| Expansiva | SARIMAX MA estacional | 13.730 | 16.888 | 1.014 |
| Expansiva | SARIMAX AR estacional | 13.732 | 16.891 | 1.014 |
| Deslizante | ETS | 13.208 | 15.974 | 0.991 |
| Deslizante | SARIMAX MA estacional | 13.852 | 17.077 | 1.039 |
| Deslizante | SARIMAX AR estacional | 13.867 | 17.072 | 1.040 |

Así, la ventaja descriptiva SARIMAX en la evaluación completa depende de su mejor desempeño relativo en el bloque de transición de 2020; fuera de ese bloque, ETS es mejor en las métricas puntuales globales. Los contrastes DM-HLN sin el bloque tienen 168 comparaciones por ventana y ninguna permanece significativa tras Holm.

**Advertencia metodológica que debe resolverse antes de llamar H5 completamente cerrado:** `lambda = 0.68` se usa fijo en todos los orígenes. La guía establece que Box–Cox debe estimarse con la muestra de entrenamiento de cada origen, junto con el escalador MASE. El escalador MASE sí se calcula por origen, pero el lambda no. Se debe justificar documentalmente que 0.68 fue fijado de forma externa y antes del protocolo, o reestimar Box–Cox solo con cada entrenamiento y repetir todos los pronósticos, métricas, intervalos, DM y sensibilidad. Hasta entonces, las conclusiones se deben rotular como condicionales a lambda fijo.

También se mantienen fijos los órdenes SARIMAX y regresores elegidos en las etapas previas con la muestra completa; el propio proyecto declara que el backtest es condicional a esas decisiones y no valida de nuevo todo el procedimiento de selección. Esta limitación debe permanecer explícita.

## Estado de los entregables técnicos revisados

| Requisito de ingeniería | Evidencia en el ZIP | Estado |
|:--|:--|:--|
| Carpetas separadas de datos, funciones, análisis y salidas | `datos/`, `R/`, `analisis/`, `salidas/`, además de `config/`, `informe/` y `figs/` | Presente |
| Funciones propias fuera del QMD | Scripts en `R/` y `analisis/` | Presente |
| README con instalación y ejecución | `README.md` con paquetes y comandos, pero versiones no fijadas | Parcial |
| `renv.lock` o equivalente completo | No se encontró `renv.lock`; `sesion-info.txt` no sustituye un lockfile completo | Pendiente |
| Semillas fijas | No se encontró una llamada `set.seed()` en los scripts inspeccionados | Pendiente de confirmar/añadir donde haya aleatoriedad |
| Historial Git de al menos 20 confirmaciones | `.git` no está en el ZIP | No verificable desde este archivo |
| Informe fuente Quarto | `informe/analisis_incidentes_motocicleta.qmd` | Presente |
| PDF y HTML finales | QMD declara HTML; no se renderizó en esta revisión | Pendiente para entrega final |
| Informe parametrizado por fecha de corte y horizonte | Hay parámetro `fecha_corte`; no se encontró parámetro `horizonte` ni demostración con dos fechas | Pendiente para H6/final |
| Producto Shiny/tablero/API | No se encontró carpeta o aplicación de consulta | Corresponde a H6/final |
| Declaración de IA | Tabla añadida al QMD | Presente como borrador; el grupo debe confirmar alcance |
| Declaración de contribuciones | No se encontró documento completo; el QMD la deja como pendiente | Pendiente |

## Plan priorizado para completar H1–H5

### Prioridad 1 — Resolver Box–Cox en la validación

Acordar si `lambda = 0.68` se fijó externamente antes del backtest. Si no existe esa justificación, modificar el flujo para estimar lambda dentro de cada conjunto de entrenamiento y repetir la validación completa. No basta con cambiar el texto del informe: los pronósticos, intervalos, métricas y pruebas deben corresponder al procedimiento actualizado.

### Prioridad 2 — Redactar H1 y H2

Añadir al QMD el problema, usuario, pregunta definitiva, justificación, objetivo general y tres a cinco objetivos específicos. Construir matriz de trazabilidad y alinear la pregunta con el horizonte de 14 días y el benchmark que se usará como referencia principal.

### Prioridad 3 — Completar H3

Preparar revisión de ocho a doce fuentes empíricas pertinentes, la tabla comparativa y el párrafo de brecha. La bibliografía metodológica no debe contarse automáticamente como literatura empírica del dominio.

### Prioridad 4 — Cerrar H4

Documentar fuente y fecha de corte; incorporar pronóstico puntual final e intervalos gaussianos y de bootstrap; completar lectura de supuestos e incertidumbre. Verificar la coherencia de notación y referencias.

### Prioridad 5 — Reproducibilidad y evidencias

Crear `renv.lock` o equivalente, fijar semillas en los procedimientos estocásticos, probar una ejecución limpia, conservar el historial Git, y revisar el README con instrucciones exactas. Adjuntar el enlace al repositorio remoto para auditar las confirmaciones.

## Alcance y límites de esta auditoría

Esta revisión cubre el ZIP recibido y los dos documentos de orientación adjuntos. No se recibió la rúbrica analítica completa que el enunciado menciona, ni se inspeccionó el historial remoto de GitHub. Tampoco fue posible ejecutar R/Rscript ni renderizar Quarto en este entorno; por ello se verificaron estáticamente los archivos y se contrastaron los resultados CSV/RDS existentes, sin afirmar una nueva reproducción integral.
