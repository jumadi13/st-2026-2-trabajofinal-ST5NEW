# Aplicación local para consultar los modelos SARIMAX y ETS validados en H5.

archivo_actual <- tryCatch(normalizePath(sys.frame(1)$ofile, mustWork = TRUE),
                           error = function(e) NULL)
# Shiny puede cambiar el directorio de trabajo a app/ al iniciar runApp("app").
# Por eso se prueban tanto el directorio actual como su carpeta padre.
directorio_actual <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
candidatos_raiz <- unique(c(
  directorio_actual,
  normalizePath(file.path(directorio_actual, ".."), winslash = "/", mustWork = FALSE),
  if (!is.null(archivo_actual)) normalizePath(file.path(dirname(archivo_actual), ".."),
                                               winslash = "/", mustWork = FALSE),
  if (!is.null(archivo_actual)) normalizePath(file.path(dirname(archivo_actual), "../.."),
                                               winslash = "/", mustWork = FALSE)
))
validas <- candidatos_raiz[vapply(candidatos_raiz, function(x) {
  file.exists(file.path(x, "README.md")) && dir.exists(file.path(x, "R"))
}, logical(1))]
if (!length(validas)) stop("Abra la aplicación desde la carpeta app/ del repositorio.")
raiz_proyecto <- normalizePath(validas[1], winslash = "/", mustWork = TRUE)
options(st5.raiz_proyecto = raiz_proyecto)

paquetes <- c("shiny", "ggplot2", "readxl", "forecast", "tsoutliers")
faltantes <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltantes)) {
  stop("Faltan paquetes. Instálelos con install.packages(c(",
       paste(sprintf('"%s"', faltantes), collapse = ", "), ")).")
}

archivo_funciones_validacion <- file.path(
  raiz_proyecto, "analisis", "funciones_validacion_cuatro_candidatos.R"
)
if (!file.exists(archivo_funciones_validacion)) {
  stop("No se encuentra analisis/funciones_validacion_cuatro_candidatos.R.")
}
sys.source(archivo_funciones_validacion, envir = .GlobalEnv)

funciones_validacion_requeridas <- c(
  "especificaciones_sarimax_validacion",
  "pronosticar_sarimax_candidato_origen",
  "con_semilla_bootstrap_cuatro"
)
funciones_validacion_faltantes <- funciones_validacion_requeridas[
  !vapply(funciones_validacion_requeridas, function(nm) {
    is.function(get0(nm, envir = .GlobalEnv, inherits = FALSE))
  }, logical(1))
]
if (length(funciones_validacion_faltantes)) {
  stop(paste("El archivo de validacion no definio:",
             paste(funciones_validacion_faltantes, collapse = ", ")))
}

archivos_R <- sort(list.files(file.path(raiz_proyecto, "R"),
                              pattern = "\\.R$", full.names = TRUE))
for (f in archivos_R) sys.source(f, envir = .GlobalEnv)
archivo_datos <- file.path(raiz_proyecto, "datos", "incidentes_viales_motos.xlsx")
datos_disponibles <- leer_serie(archivo_datos, frecuencia = 7L)
fecha_minima <- min(as.Date(datos_disponibles$fechas)) + 729L
fecha_maxima <- max(as.Date(datos_disponibles$fechas))

ui <- shiny::fluidPage(
  shiny::titlePanel("Consulta de pronósticos de incidentes viales de motocicleta"),
  shiny::p("Seleccione el modelo, la fecha de corte y el horizonte para generar el pronóstico."),
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      shiny::dateInput(
        "fecha_corte", "Fecha de corte del entrenamiento",
        value = fecha_maxima, min = fecha_minima, max = fecha_maxima,
        format = "yyyy-mm-dd", language = "es"
      ),
      shiny::numericInput("horizonte", "Horizonte (días)",
                          value = 14, min = 1, max = 30, step = 1),
      shiny::selectInput(
        "modelo", "Modelo de pronóstico",
        choices = c(
          "Suavizamiento exponencial (ETS automático)" = "ETS_automatico",
          "SARIMAX-AR estacional (1,1,1)(1,0,0)[7]" = "SARIMAX_AR_estacional",
          "SARIMAX-MA estacional (1,1,1)(0,0,1)[7]" = "SARIMAX_MA_estacional"
        ),
        selected = "ETS_automatico"
      ),
      shiny::actionButton("ejecutar", "Reestimar y pronosticar", class = "btn-primary"),
      shiny::hr(),
      shiny::helpText(
        paste0("Datos disponibles: ", format(min(as.Date(datos_disponibles$fechas))),
               " a ", format(fecha_maxima), ".")
      )
    ),
    shiny::mainPanel(
      shiny::uiOutput("resumen"),
      shiny::plotOutput("grafico", height = "430px"),
      shiny::h4("Pronósticos e intervalos"),
      shiny::tableOutput("tabla")
    )
  )
)

server <- function(input, output, session) {
  resultado <- shiny::eventReactive(input$ejecutar, {
    shiny::validate(
      shiny::need(!is.null(input$fecha_corte), "Seleccione una fecha de corte."),
      shiny::need(length(input$horizonte) == 1L && is.finite(input$horizonte) &&
                    input$horizonte >= 1 && input$horizonte <= 30,
                  "El horizonte debe ser un número entre 1 y 30 días.")
    )
    shiny::withProgress(message = "Reestimando el modelo seleccionado...", value = 0, {
      pronosticar_operativo(
        archivo = archivo_datos,
        fecha_corte = input$fecha_corte,
        horizonte = as.integer(input$horizonte),
        modelo = input$modelo
      )
    })
  }, ignoreInit = TRUE)

  output$resumen <- shiny::renderUI({
    res <- resultado()
    if (is.null(res)) {
      return(shiny::p("Seleccione los parámetros y pulse «Reestimar y pronosticar» para generar la consulta."))
    }
    shiny::tagList(
      shiny::h4(res$resumen$modelo),
      shiny::p(paste0(
        "Entrenamiento: ", format(res$resumen$primer_dia_entrenamiento),
        " a ", format(res$resumen$fecha_corte), " (",
        res$resumen$n_entrenamiento, " observaciones)."
      )),
      shiny::p(paste0(
        "Lambda Box-Cox estimado: ", format(round(res$resumen$lambda, 2), nsmall = 2),
        if (grepl("^ETS", res$resumen$modelo)) {
          ". Ajuste univariado automático, sin regresores de calendario ni intervención LS."
        } else {
          paste0(
            ". Atípicos retenidos: ", res$resumen$n_atipicos,
            ". Regresores de calendario: ", res$resumen$n_regresores_calendario,
            ". Intervención LS: ",
            if (isTRUE(res$resumen$intervencion_LS_incluida)) "incluida" else "no incluida",
            ". Total de variables exógenas: ", res$resumen$n_variables_exogenas, "."
          )
        }
      )),
      shiny::p(paste0(
        "Último dato disponible en el archivo: ",
        format(res$resumen$ultimo_dato_disponible), "."
      )),
      shiny::p(paste0(
        "Intervalos bootstrap: ", format(res$resumen$npaths_bootstrap, big.mark = "."),
        " trayectorias simuladas con remuestreo de innovaciones residuales; semilla ",
        res$resumen$seed_bootstrap, "."
      ))
    )
  })

  output$grafico <- shiny::renderPlot({
    res <- shiny::req(resultado())
    historia <- utils::tail(res$historico, 120)
    fc <- res$pronosticos
    ggplot2::ggplot() +
      ggplot2::geom_ribbon(
        data = fc,
        ggplot2::aes(x = fecha, ymin = inferior95, ymax = superior95),
        fill = "grey85"
      ) +
      ggplot2::geom_ribbon(
        data = fc,
        ggplot2::aes(x = fecha, ymin = inferior80, ymax = superior80),
        fill = "grey65"
      ) +
      ggplot2::geom_line(
        data = historia,
        ggplot2::aes(x = fecha, y = observado),
        size = 0.55
      ) +
      ggplot2::geom_line(
        data = fc,
        ggplot2::aes(x = fecha, y = inferior95_bootstrap),
        linetype = "dashed", colour = "grey35", size = 0.45
      ) +
      ggplot2::geom_line(
        data = fc,
        ggplot2::aes(x = fecha, y = superior95_bootstrap),
        linetype = "dashed", colour = "grey35", size = 0.45
      ) +
      ggplot2::geom_line(
        data = fc,
        ggplot2::aes(x = fecha, y = pronostico),
        size = 0.8
      ) +
      ggplot2::labs(
        title = paste("Serie observada reciente y pronóstico", resultado()$resumen$modelo),
        x = "Fecha", y = "Número diario de incidentes",
        caption = "Bandas sombreadas: intervalos gaussianos analíticos. Límites discontinuos: intervalos por bootstrap de residuos (95 %)."
      ) +
      ggplot2::theme_minimal()
  })

  output$tabla <- shiny::renderTable({
    res <- shiny::req(resultado())
    z <- res$pronosticos
    z$fecha <- format(z$fecha, "%Y-%m-%d")
    names(z) <- c(
      "Fecha", "Pronóstico",
      "Gaussiano: inf. 80 %", "Gaussiano: sup. 80 %",
      "Gaussiano: inf. 95 %", "Gaussiano: sup. 95 %",
      "Bootstrap: inf. 80 %", "Bootstrap: sup. 80 %",
      "Bootstrap: inf. 95 %", "Bootstrap: sup. 95 %"
    )
    z[, -1] <- lapply(z[, -1, drop = FALSE], round, digits = 1)
    z
  }, striped = TRUE, bordered = TRUE, spacing = "s", digits = 1)
}

shiny::shinyApp(ui = ui, server = server)
