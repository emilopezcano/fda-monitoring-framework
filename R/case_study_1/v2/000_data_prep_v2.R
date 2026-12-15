## Load system settings, required packages, parameters and helper functions
source("R/000_setup.R")

# Read data files

## List of files to be read
ifiles <- list.files(
  path = "data/case_study_1",
  pattern = "\\.xlsx$",
  full.names = TRUE
)

## Read files and combine into a single data.table
ldata <- lapply(
  ifiles,
  readxl::read_excel,
  sheet = 1,
  col_names = TRUE,
  guess_max = 24000
)

data_contaminacion <- data.table::rbindlist(
  ldata,
  fill = TRUE
)

## Set appropriate names (in Spanish)
setnames(
  data_contaminacion,
  c(
    "fecha",
    "hora",
    "magnitud",
    "tipo_estacion",
    "zona",
    "estacion",
    "concentracion_horaria"
  )
)

## Convert date column to Date type
data_contaminacion[,
  fecha := as.Date(fecha)
]

# Data Processing

## Parameters for data processing

### Concentration limit for filtering observations
limite_concentracion <- 200

### Study area
zona_estudio <- "Interior M-30"

### Excluded stations
estaciones_excluidas <- c(
  "Plaza de España"
)


## Filtering observations

data_tratamiento <- copy(data_contaminacion)

data_interior_m30 <- data_tratamiento[
  zona == zona_estudio &
    !estacion %in% estaciones_excluidas
]


incompletas <- data_interior_m30[
  is_working_day(fecha),
  .(borde = any(is.na(concentracion_horaria[hora == 1 | hora == 24]))),
  by = .(estacion, fecha)
][borde == TRUE]


# The regression is fitted on Phase I only, so these gaps must be in Phase I
stopifnot(all(incompletas$fecha >= periodo_fase1[1] &
                incompletas$fecha <= periodo_fase1[2]))

for (i in seq_len(nrow(incompletas))) {
  
  est <- incompletas$estacion[i]
  dia <- incompletas$fecha[i]
  
  ancho <- data.table::dcast(
    data_interior_m30[fecha >= max(dia - 15, periodo_fase1[1]) &
                        fecha <= min(dia + 15, periodo_fase1[2])],
    fecha + hora ~ estacion,
    value.var = "concentracion_horaria"
  )
  
  # The neighbours below are only valid for this station
  stopifnot(est == "Barrio del Pilar")
  predictoras <- c("Plaza de Castilla", "Cuatro Caminos", "Ramón y Cajal")
  
  ajuste <- na.omit(ancho[fecha != dia, c(est, predictoras), with = FALSE])
  huecos <- ancho[fecha == dia][is.na(get(est))]
  
  coefs <- lm.fit(
    cbind(1, as.matrix(ajuste[, ..predictoras])),
    ajuste[[est]]
  )$coefficients
  
  pred <- drop(cbind(1, as.matrix(huecos[, ..predictoras])) %*% coefs)
  stopifnot(!anyNA(pred))
  
  data_interior_m30[
    estacion == est & fecha == dia & hora %in% huecos$hora,
    concentracion_horaria := pmax(pred, 0)[match(hora, huecos$hora)]
  ]
  
  cat(est, format(dia), "horas:", huecos$hora, "\n  valores:",
      round(pmax(pred, 0), 1), "\n")
}

## Phase I and Phase II samples (same calendar rule, see 001_helper_functions.R)

data_phase1 <- select_working_days(data_interior_m30, periodo_fase1)
data_monitoreo <- select_working_days(data_interior_m30, periodo_fase2)

## Daily matrices for Phase I

fechas_phase1 <- sort(unique(data_phase1$fecha))

orden_estaciones <- sort(unique(data_phase1$estacion))

matrices_phase1 <- lapply(
  fechas_phase1,
  function(f) {
    create_functional_matrix(
      data_phase1[fecha == f],
      orden_estaciones
    )
  }
)

names(matrices_phase1) <- as.character(fechas_phase1)

matrices_phase1 <- lapply(
  matrices_phase1,
  interpolate_matrix
)


prototype <- tibble(
  hora = 1:24,
  proto = colMeans(
    do.call(rbind, matrices_phase1)
  )
)

gdata <- data_monitoreo |>
  dplyr::select(
    fecha,
    estacion,
    hora,
    concentracion_horaria
  ) |>
  arrange(fecha, estacion, hora) |>
  group_by(fecha, estacion) |>
  mutate(
    concentracion_horaria = na_interpolation(concentracion_horaria)
  ) |>
  ungroup() |>
  group_by(fecha, hora) |>
  summarise(
    concentracion_horaria_med = mean(concentracion_horaria),
    .groups = "drop"
  ) |>
  mutate(
    semana = as.integer(
      as.Date(fecha) - as.Date("2020-03-02")
    ) %/% 7 + 1L,
    
    wday = factor(
      lubridate::wday(fecha, week_start = 1),
      levels = 1:5,
      labels = c(
        "Monday",
        "Tuesday",
        "Wednesday",
        "Thursday",
        "Friday"
      )
    )
  )

# ------------------------------------------------------------
# 2. Weekly panel labels
# ------------------------------------------------------------

lfacets <- gdata |>
  group_by(semana) |>
  summarise(
    periodo = paste(range(fecha), collapse = " to "),
    .groups = "drop"
  ) |>
  with(setNames(periodo, semana))

# ------------------------------------------------------------
# 3. Function to generate weekly profiles
# ------------------------------------------------------------

plot_weekly_profiles <- function(data, title, y_step,
                                 prototype, lfacets) {
  
  ggplot(
    data,
    aes(
      x = hora,
      y = concentracion_horaria_med,
      colour = wday,
      group = fecha
    )
  ) +
    
    geom_line(linewidth = 0.6) +
    
    geom_point(size = 0.2) +
    
    facet_wrap(
      ~semana,
      ncol = 2,
      labeller = as_labeller(lfacets)
    ) +
    
    geom_line(
      data = prototype,
      aes(
        x = hora,
        y = proto,
        linewidth = "Phase I mean"
      ),
      inherit.aes = FALSE,
      colour = "black",
      linetype = 2
    ) +
    
    labs(
      title = title,
      x = "Hour",
      y = expression(NO[2] ~ "(" * mu * "g/" * m^3 * ")"),
      colour = "Weekday",
      linewidth = ""
    ) +
    
    scale_linewidth_manual(
      values = 1,
      breaks = "Phase I mean"
    ) +
    
    scale_x_continuous(
      breaks = c(0, 6, 12, 18, 24)
    ) +
    
    scale_y_continuous(
      breaks = scales::breaks_width(y_step)
    ) +
    
    theme_bw() +
    
    theme(
      legend.position = "top",
      legend.box = "vertical",
      legend.title = element_text(size = 18, face = "bold"),
      legend.text = element_text(size = 18),
      
      plot.title = element_text(
        size = 18,
        face = "bold",
        hjust = 0.5
      ),
      
      axis.title = element_text(size = 18),
      axis.text = element_text(size = 18),
      
      strip.text = element_text(size = 16, face = "bold"),
      
      panel.spacing.x = grid::unit(1.5, "cm"),
      panel.spacing.y = grid::unit(0.8, "cm"),
      
      plot.margin = margin(10, 10, 10, 10)
    ) +
    
    guides(
      linewidth = guide_legend(order = 1),
      colour = guide_legend(order = 2, nrow = 1)
    )
}

# ------------------------------------------------------------
# 4. Figure 5(a): 2–27 March 2020
# ------------------------------------------------------------

p1 <- plot_weekly_profiles(
  data = filter(gdata, semana %in% 1:4),
  title = "Overview of Phase II case study data (a)",
  y_step = 20,
  prototype = prototype,
  lfacets = lfacets
)

# ------------------------------------------------------------
# 5. Figure 5(b): 30 March–30 April 2020
# ------------------------------------------------------------

p2 <- plot_weekly_profiles(
  data = filter(gdata, semana %in% 5:9),
  title = "Overview of Phase II case study data (b)",
  y_step = 10,
  prototype = prototype,
  lfacets = lfacets
)



#-------------------------------------------------------------------------------
# Save figure
#-------------------------------------------------------------------------------

output_dir <- "results/case_study_1/figures"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

filename_base <- paste0(
  "Weekly grouping of working-day NO2 profiles, ",
  "with the Phase I mean profile as reference (dashed line)"
)

ggsave(
  filename = file.path(
    output_dir,
    paste0(filename_base, " - (a) 2-27 March 2020.pdf")
  ),
  plot = p1,
  device = cairo_pdf,
  width = 11,
  height = 8,
  units = "in",
  dpi = 300
)

ggsave(
  filename = file.path(
    output_dir,
    paste0(filename_base, " - (b) 30 March-30 April 2020.pdf")
  ),
  plot = p2,
  device = cairo_pdf,
  width = 11,
  height = 11,
  units = "in",
  dpi = 300
)



