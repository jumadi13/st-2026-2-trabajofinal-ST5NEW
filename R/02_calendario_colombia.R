# -----------------------------------------------------------------------------
# 02_calendario_colombia.R
# Calendario nacional colombiano y regresores exogenos deterministas.
# -----------------------------------------------------------------------------

# La lista de festivos nacionales sigue el articulo 1 de la Ley 51 de 1983.
# Texto oficial: https://www.funcionpublica.gov.co/eva/gestornormativo/norma.php?i=4954
# Las fechas trasladables se observan el lunes siguiente cuando no caen lunes.

#' Calcular el Domingo de Pascua mediante el algoritmo gregoriano de Meeus
#' @param anio Año calendario.
#' @return Fecha de Domingo de Pascua.
fecha_pascua_gregoriana <- function(anio) {
  anio <- as.integer(anio)
  if (length(anio) != 1L || is.na(anio) || anio < 1583L || anio > 4099L) {
    stop("'anio' debe estar entre 1583 y 4099.", call. = FALSE)
  }
  a <- anio %% 19L
  b <- anio %/% 100L
  c <- anio %% 100L
  d <- b %/% 4L
  e <- b %% 4L
  f <- (b + 8L) %/% 25L
  g <- (b - f + 1L) %/% 3L
  h <- (19L * a + b - d - g + 15L) %% 30L
  i <- c %/% 4L
  k <- c %% 4L
  l <- (32L + 2L * e + 2L * i - h - k) %% 7L
  m <- (a + 11L * h + 22L * l) %/% 451L
  z <- h + l - 7L * m + 114L
  mes <- z %/% 31L
  dia <- (z %% 31L) + 1L
  as.Date(sprintf("%04d-%02d-%02d", anio, mes, dia))
}

#' Trasladar una fecha festiva al lunes siguiente segun la Ley 51 de 1983
#' @param fecha Fecha original.
#' @return Fecha de descanso observado.
trasladar_al_lunes_colombia <- function(fecha) {
  fecha <- as.Date(fecha)
  dia_iso <- as.integer(format(fecha, "%u")) # lunes=1, domingo=7
  fecha + ((8L - dia_iso) %% 7L)
}

#' Construir la tabla de festivos nacionales de Colombia para un rango de años
#' @param anios Vector de años.
#' @return Tabla con fecha original, fecha observada, categoría y regla.
festivos_nacionales_colombia <- function(anios) {
  anios <- sort(unique(as.integer(anios)))
  if (!length(anios) || anyNA(anios) || any(anios < 1583L | anios > 4099L)) {
    stop("'anios' debe contener años entre 1583 y 4099.", call. = FALSE)
  }
  filas <- list()
  agregar_fecha <- function(anio, nombre, fecha, categoria,
                            trasladable = FALSE, regla = "Ley 51 de 1983") {
    original <- as.Date(fecha)
    observada <- if (isTRUE(trasladable)) {
      trasladar_al_lunes_colombia(original)
    } else original
    filas[[length(filas) + 1L]] <<- data.frame(
      anio = as.integer(anio), nombre = nombre, fecha_original = original,
      fecha_observada = observada, categoria = categoria,
      trasladable = isTRUE(trasladable), regla = regla,
      stringsAsFactors = FALSE
    )
  }
  agregar_fija <- function(anio, nombre, mes, dia, categoria,
                           trasladable = FALSE) {
    agregar_fecha(anio, nombre,
      as.Date(sprintf("%04d-%02d-%02d", anio, mes, dia)),
      categoria, trasladable
    )
  }

  for (anio in anios) {
    # Festivos de fecha fija que no se trasladan al lunes.
    agregar_fija(anio, "Año Nuevo", 1, 1, "Fijo")
    agregar_fija(anio, "Día del Trabajo", 5, 1, "Fijo")
    agregar_fija(anio, "Independencia de Colombia", 7, 20, "Fijo")
    agregar_fija(anio, "Batalla de Boyacá", 8, 7, "Fijo")
    agregar_fija(anio, "Inmaculada Concepción", 12, 8, "Fijo")
    agregar_fija(anio, "Navidad", 12, 25, "Fijo")

    # Festividades de fecha fija cuyo descanso se traslada al lunes siguiente.
    agregar_fija(anio, "Día de los Reyes Magos", 1, 6, "Ley Emiliani", TRUE)
    agregar_fija(anio, "Día de San José", 3, 19, "Ley Emiliani", TRUE)
    agregar_fija(anio, "San Pedro y San Pablo", 6, 29, "Ley Emiliani", TRUE)
    agregar_fija(anio, "Asunción de la Virgen", 8, 15, "Ley Emiliani", TRUE)
    agregar_fija(anio, "Día de la Raza", 10, 12, "Ley Emiliani", TRUE)
    agregar_fija(anio, "Todos los Santos", 11, 1, "Ley Emiliani", TRUE)
    agregar_fija(anio, "Independencia de Cartagena", 11, 11, "Ley Emiliani", TRUE)

    pascua <- fecha_pascua_gregoriana(anio)
    agregar_fecha(anio, "Jueves Santo", pascua - 3, "Semana Santa")
    agregar_fecha(anio, "Viernes Santo", pascua - 2, "Semana Santa")
    agregar_fecha(anio, "Ascensión del Señor", pascua + 39,
                  "Temporal", TRUE, "Fecha calculada desde Pascua y trasladada por Ley 51 de 1983")
    agregar_fecha(anio, "Corpus Christi", pascua + 60,
                  "Temporal", TRUE, "Fecha calculada desde Pascua y trasladada por Ley 51 de 1983")
    agregar_fecha(anio, "Sagrado Corazón de Jesús", pascua + 68,
                  "Temporal", TRUE, "Fecha calculada desde Pascua y trasladada por Ley 51 de 1983")
  }

  resultado <- do.call(rbind, filas)
  resultado <- resultado[order(resultado$fecha_observada,
                               resultado$fecha_original, resultado$nombre), ]
  rownames(resultado) <- NULL
  resultado
}

#' Construir variables de calendario colombiano alineadas con fechas diarias
#'
#' Las variables de festivos se codifican en grupos no redundantes: festivos
#' fijos, festivos trasladables, Jueves Santo y Viernes Santo. Se agregan
#' indicadores de días previos a Semana Santa, viernes previo y martes posterior
#' a un festivo trasladado, y vísperas de Navidad y Año Nuevo.
#'
#' @param fechas Vector de fechas diarias.
#' @return Tabla de calendario, una fila por fecha.
crear_calendario_colombia <- function(fechas) {
  fechas <- as.Date(fechas)
  if (!length(fechas) || anyNA(fechas)) {
    stop("'fechas' debe contener fechas válidas.", call. = FALSE)
  }
  if (anyDuplicated(fechas)) stop("'fechas' no puede contener duplicados.", call. = FALSE)
  anios <- seq.int(as.integer(format(min(fechas), "%Y")) - 1L,
                   as.integer(format(max(fechas), "%Y")) + 1L)
  festivos <- festivos_nacionales_colombia(anios)
  tabla <- data.frame(fecha = fechas, stringsAsFactors = FALSE)

  marcar <- function(fechas_objetivo) as.integer(fechas %in% as.Date(fechas_objetivo))
  festivos_fijos <- festivos$fecha_observada[festivos$categoria == "Fijo"]
  festivos_emiliani <- festivos$fecha_observada[festivos$categoria %in%
    c("Ley Emiliani", "Temporal")]
  jueves <- festivos$fecha_observada[festivos$nombre == "Jueves Santo"]
  viernes <- festivos$fecha_observada[festivos$nombre == "Viernes Santo"]
  pascuas <- do.call(c, lapply(anios, fecha_pascua_gregoriana))
  dias_previos <- do.call(c, lapply(pascuas, function(p) p + c(-6L, -5L, -4L)))
  # Un fin de semana largo puede comenzar tanto por un festivo trasladado
  # como por uno cuya fecha original cae lunes. Se identifican todos los
  # lunes festivos; el viernes previo se etiqueta como posible salida de puente
  # y el martes siguiente como posible retorno, sin asumir que sean no laborales.
  festivos_lunes <- festivos[
    format(festivos$fecha_observada, "%u") == "1", , drop = FALSE
  ]
  viernes_puente <- festivos_lunes$fecha_observada - 3L
  martes_retorno <- festivos_lunes$fecha_observada + 1L

  tabla$dia_semana <- c("lunes", "martes", "miércoles", "jueves",
                         "viernes", "sábado", "domingo")[
    as.integer(format(fechas, "%u"))]
  # Se omite domingo como categoría de referencia para evitar colinealidad.
  for (i in seq_len(6L)) {
    tabla[[paste0("dia_", c("lunes", "martes", "miercoles", "jueves",
                            "viernes", "sabado")[i])]] <- as.integer(
      as.integer(format(fechas, "%u")) == i
    )
  }
  tabla$festivo_fijo <- marcar(festivos_fijos)
  tabla$festivo_ley_emiliani <- marcar(festivos_emiliani)
  tabla$dias_previos_semana_santa <- marcar(dias_previos)
  tabla$jueves_santo <- marcar(jueves)
  tabla$viernes_santo <- marcar(viernes)
  tabla$puente_viernes_previo <- marcar(viernes_puente)
  tabla$retorno_martes_posterior_festivo <- marcar(martes_retorno)
  tabla$vispera_navidad <- as.integer(format(fechas, "%m-%d") == "12-24")
  tabla$vispera_ano_nuevo <- as.integer(format(fechas, "%m-%d") == "12-31")
  tabla$festivo_colombia <- as.integer(
    tabla$festivo_fijo == 1L | tabla$festivo_ley_emiliani == 1L |
      tabla$jueves_santo == 1L | tabla$viernes_santo == 1L
  )

  nombres_por_fecha <- split(festivos$nombre, as.character(festivos$fecha_observada))
  nombres_por_fecha <- lapply(nombres_por_fecha, unique)
  tabla$nombre_festivo <- vapply(as.character(fechas), function(f) {
    nombres <- nombres_por_fecha[[f]]
    if (is.null(nombres)) "" else paste(nombres, collapse = "; ")
  }, character(1))
  tabla
}

#' Crear la matriz de regresores de calendario para estimación y pronóstico
#' @param calendario Tabla generada por crear_calendario_colombia().
#' @return Matriz numérica alineada con el calendario.
crear_xreg_calendario <- function(calendario) {
  requeridas <- c(
    paste0("dia_", c("lunes", "martes", "miercoles", "jueves", "viernes", "sabado")),
    "festivo_fijo", "festivo_ley_emiliani", "dias_previos_semana_santa",
    "jueves_santo", "viernes_santo", "puente_viernes_previo",
    "retorno_martes_posterior_festivo", "vispera_navidad", "vispera_ano_nuevo"
  )
  faltantes <- setdiff(requeridas, names(calendario))
  if (length(faltantes)) {
    stop("Faltan columnas del calendario: ", paste(faltantes, collapse = ", "),
         call. = FALSE)
  }
  xreg <- as.matrix(calendario[, requeridas, drop = FALSE])
  storage.mode(xreg) <- "double"
  if (any(!is.finite(xreg))) stop("La matriz de calendario contiene valores no finitos.",
                                  call. = FALSE)
  xreg
}

#' Contrastar conjuntamente los efectos de día de semana mediante una prueba F
#'
#' Es un contraste exploratorio OLS. Como los conteos diarios pueden tener
#' autocorrelación, su p-valor no sustituye la prueba conjunta en el SARIMAX
#' con errores ARIMA que se realizará en la etapa de estimación.
#' @param serie Conteos o serie transformada.
#' @param xreg Matriz de calendario.
#' @return Resumen de la prueba F exploratoria.
prueba_f_dias_semana <- function(serie, xreg) {
  y <- as.numeric(serie)
  xreg <- as.matrix(xreg)
  columnas <- grep("^dia_", colnames(xreg), value = TRUE)
  if (length(y) != nrow(xreg) || length(columnas) != 6L ||
      any(!is.finite(y)) || any(!is.finite(xreg))) {
    stop("No se puede calcular la prueba F: revise serie y seis indicadores semanales.",
         call. = FALSE)
  }
  datos <- data.frame(y = y, xreg[, columnas, drop = FALSE], check.names = FALSE)
  modelo_restringido <- stats::lm(y ~ 1, data = datos)
  modelo_completo <- stats::lm(y ~ ., data = datos)
  prueba <- stats::anova(modelo_restringido, modelo_completo)
  data.frame(
    contraste = "Seis indicadores de día de semana frente a intercepto",
    F = as.numeric(prueba$F[2]),
    grados_libertad_num = as.numeric(prueba$Df[2]),
    grados_libertad_den = stats::df.residual(modelo_completo),
    valor_p = as.numeric(prueba$`Pr(>F)`[2]),
    alcance = "Exploratorio OLS; requiere confirmación con errores ARIMA",
    stringsAsFactors = FALSE
  )
}


#' Retirar la media deterministica semanal antes de identificar la EACF
#'
#' Ajusta la serie sobre seis indicadores de dia de semana (domingo de
#' referencia) y devuelve los residuos. Se utiliza para que la EACF no
#' identifique como ARMA la estacionalidad semanal fija. El modelo SARIMA
#' posterior se estima sobre la serie original; este ajuste solo prepara la
#' identificacion de la estructura de errores.
#' @param serie Serie transformada alineada con el calendario.
#' @param xreg_calendario Matriz/tabla de variables de calendario.
#' @return Lista con residuos, valores ajustados, coeficientes y modelo OLS.
retirar_media_deterministica_semanal <- function(serie, xreg_calendario) {
  y <- as.numeric(serie)
  xreg_calendario <- as.data.frame(xreg_calendario, check.names = FALSE)
  columnas <- grep("^dia_", names(xreg_calendario), value = TRUE)
  if (length(y) != nrow(xreg_calendario) || length(columnas) != 6L ||
      any(!is.finite(y))) {
    stop("La serie y los seis indicadores semanales deben estar completos y alineados.",
         call. = FALSE)
  }
  X <- xreg_calendario[, columnas, drop = FALSE]
  if (any(!is.finite(as.matrix(X)))) {
    stop("Los indicadores de dia de semana contienen valores no finitos.",
         call. = FALSE)
  }
  datos <- data.frame(y = y, X, check.names = FALSE)
  ajuste <- stats::lm(y ~ ., data = datos)
  residuos <- stats::ts(
    as.numeric(stats::residuals(ajuste)),
    start = stats::start(serie),
    frequency = stats::frequency(serie)
  )
  list(
    residuos = residuos,
    ajustados = stats::ts(as.numeric(stats::fitted(ajuste)),
                          start = stats::start(serie),
                          frequency = stats::frequency(serie)),
    coeficientes = stats::coef(ajuste),
    modelo = ajuste,
    columnas = columnas
  )
}
