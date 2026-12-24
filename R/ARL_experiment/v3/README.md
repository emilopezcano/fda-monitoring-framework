# Estudio ARL — v3

El paquete contiene 43 scripts R: 7 comunes y 36 individuales. Los
scripts comunes conservan el código entregado previamente, con los nombres
exactos esperados por el script maestro.

## Instalación

Extraiga el ZIP en la raíz del repositorio del artículo. La estructura
incluida es R/ARL_experiment/v3/; no cree otro nivel R dentro de R.

El paquete complementa el proyecto original: no sustituye R/000_setup.R
ni incluye el código original de func.sim.set() o fda_stats_pkg().
Dichas funciones y sus dependencias deben estar disponibles. Debe conservarse
el valor de depth.mode utilizado originalmente. Si se define en otro script
del proyecto, cárguelo antes de ejecutar ARL1; no se ha supuesto un método
de profundidad.

Paquetes utilizados: foreach, doRNG, doSNOW, fda, fda.usc, fdahotelling y qcr.

## Primera prueba

Desde la raíz del repositorio:

```r
arl_target <- 200
arl_run <- list(calibration = TRUE, validation = TRUE,
                ARL1 = FALSE, results = FALSE)
source("R/ARL_experiment/v3/bootstrap/1A_t2_boot_100_50.R")
```

Una vez aceptado alpha*, ejecutar las etapas restantes:

```r
arl_run <- list(calibration = FALSE, validation = FALSE,
                ARL1 = TRUE, results = TRUE)
source("R/ARL_experiment/v3/bootstrap/1A_t2_boot_100_50.R")
```

Se pueden ejecutar juntas las cuatro etapas definiendo los cuatro valores
como TRUE. Para ARL0 = 370, cambie arl_target a 370 y ejecute calibración
y validación antes de ARL1.

## Estudio completo

En 000_run_ARL.R defina target_ARL (200 o 370).
selected_jobs <- NULL ejecuta las 36 configuraciones. Para una sola,
use selected_jobs <- "1A_t2_boot_100_50". Desde la raíz:

```r
source("R/ARL_experiment/v3/000_run_ARL.R")
```

El maestro conserva execution_log.csv de la última ejecución; los
resultados científicos de cada objetivo se guardan por separado.

## Diseño

- 1A/1B: delta = c(0, 0.3, 0.5, 0.7, 0.9);
  n1/n2 = 100/50, 150/100, 200/100.
- 2A/2B: eta = c(0, 0.3, 0.5, 0.6);
  n1/n2 = 40/20, 60/40, 80/40.
- Estadísticos Hotelling, StdL1 y StdL2.
- Método bootstrap suavizado original únicamente.
- Fase I limpia sin depuración para cambio cero. Para cambio distinto
  de cero: 5% de contaminación y depuración por profundidad.
- alpha* calibrado globalmente por configuración y fijo durante ARL1.

## Resultados

results/ARL_experiment/v3/<job_id>/ARL0_<objetivo>/
contiene calibración, validación, simulación y tablas individuales.
results/ARL_experiment/v3/summary/ARL0_<objetivo>/
contiene los consolidados y una tabla por escenario.

La censura se reporta por separado; la media restringida no sustituye el
ARL incondicional. La validación exige ausencia de censura y cumplimiento
de la tolerancia. Si se modifica max_RL o B, deben repetirse calibración
y validación. Las comprobaciones fuera de tolerancia del ARL0 independiente
en 005 se reportan y deben investigarse.

pilot_cache.rds conserva simulaciones piloto para reutilizar candidatos
de alpha; puede ocupar varios MB por configuración.

## Verificación

Se verificaron los nombres, las 36 combinaciones, las referencias de
archivos y la integridad del ZIP. No se ejecutaron simulaciones en R:
el entorno de preparación carece de Rscript y del repositorio original.
Se recomienda probar una configuración y comprobar que fda_stats_pkg()
con argumentos explícitos reproduce los estadísticos originales antes
de lanzar los experimentos restantes.
