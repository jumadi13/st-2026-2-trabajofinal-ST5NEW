# -----------------------------------------------------------------------------
# 00_lectura.R
# Lectura y construccion de la serie diaria de incidentes viales de motocicleta.
# -----------------------------------------------------------------------------

#' Leer y agregar los incidentes en una serie diaria
#'
#' Lee el archivo original, conserva una observacion por combinacion de
#' NRO_RADICADO y FECHA_INCIDENTE, completa el calendario diario y construye
#' una serie ts con frecuencia estacional 7 (ciclo semanal).
#'
#' @param archivo Ruta al archivo .xlsx o .csv original.
#' @param fecha_corte Fecha maxima que se desea incluir. NULL conserva toda la
#'   muestra disponible.
#' @param frecuencia Frecuencia de la serie ts. Para el ciclo semanal diario,
#'   usar 7.
#' @param col_radicado Nombre de la columna identificadora del incidente.
#' @param col_fecha Nombre de la columna con la fecha del incidente.
#' @return Lista con los registros depurados, calendario, conteos, serie y
#'   resumen de la construccion.
leer_serie <- function(archivo,
                       fecha_corte = NULL,
                       frecuencia = 7,
                       col_radicado = "NRO_RADICADO",
                       col_fecha = "FECHA_INCIDENTE") {
  if (!file.exists(archivo)) {
    stop("No existe el archivo de datos: ", archivo, call. = FALSE)
  }
  if (length(frecuencia) != 1L || !is.finite(frecuencia) ||
      frecuencia < 2 || frecuencia != as.integer(frecuencia)) {
    stop("'frecuencia' debe ser un entero mayor o igual que 2.", call. = FALSE)
  }

  extension <- tolower(tools::file_ext(archivo))
  if (extension %in% c("xlsx", "xls")) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Instale el paquete 'readxl' para leer archivos Excel.", call. = FALSE)
    }
    base <- as.data.frame(readxl::read_excel(archivo))
  } else if (extension == "csv") {
    base <- utils::read.csv(archivo, stringsAsFactors = FALSE,
                            check.names = FALSE, fileEncoding = "UTF-8")
  } else {
    stop("Formato no soportado. Use un archivo .xlsx, .xls o .csv.", call. = FALSE)
  }

  columnas_faltantes <- setdiff(c(col_radicado, col_fecha), names(base))
  if (length(columnas_faltantes) > 0L) {
    stop("Faltan columnas requeridas: ",
         paste(columnas_faltantes, collapse = ", "), call. = FALSE)
  }

  n_original <- nrow(base)
  fecha <- as.Date(base[[col_fecha]])
  radicado <- trimws(as.character(base[[col_radicado]]))
  validos <- !is.na(fecha) & !is.na(radicado) & nzchar(radicado)
  eventos <- data.frame(
    radicado = radicado[validos],
    fecha = fecha[validos],
    stringsAsFactors = FALSE
  )

  if (!is.null(fecha_corte)) {
    fecha_corte <- as.Date(fecha_corte)
    if (length(fecha_corte) != 1L || is.na(fecha_corte)) {
      stop("'fecha_corte' debe ser una fecha valida o NULL.", call. = FALSE)
    }
    eventos <- eventos[eventos$fecha <= fecha_corte, , drop = FALSE]
  }

  n_validos <- nrow(eventos)
  eventos <- unique(eventos)
  n_unicos <- nrow(eventos)
  if (n_unicos == 0L) {
    stop("No hay eventos validos en el periodo solicitado.", call. = FALSE)
  }

  eventos <- eventos[order(eventos$fecha, eventos$radicado), , drop = FALSE]
  fechas <- seq(min(eventos$fecha), max(eventos$fecha), by = "day")
  conteos <- tabulate(match(eventos$fecha, fechas), nbins = length(fechas))
  serie <- stats::ts(conteos, frequency = as.integer(frecuencia))
  calendario <- data.frame(fecha = fechas, incidentes = as.integer(conteos))

  resumen <- data.frame(
    medida = c("Registros en el archivo", "Registros con radicado y fecha validos",
               "Combinaciones unicas de radicado y fecha", "Duplicados eliminados",
               "Dias calendario", "Primer dia", "Ultimo dia", "Media diaria",
               "Desviacion estandar diaria", "Minimo diario", "Maximo diario"),
    valor = c(n_original, n_validos, n_unicos, n_validos - n_unicos,
              length(fechas), as.character(min(fechas)), as.character(max(fechas)),
              mean(conteos), stats::sd(conteos), min(conteos), max(conteos)),
    stringsAsFactors = FALSE
  )

  list(
    eventos = eventos,
    calendario = calendario,
    fechas = fechas,
    conteos = as.integer(conteos),
    serie = serie,
    frecuencia = as.integer(frecuencia),
    resumen = resumen,
    n_original = n_original,
    n_validos = n_validos,
    n_unicos = n_unicos,
    n_duplicados = n_validos - n_unicos
  )
}
